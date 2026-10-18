/* -----------------------------------------------------------------------------
   KO - Computer Simulation of Dynamic Phenomena

   See the README file in the top-level directory.
----------------------------------------------------------------------------- */

#include "verlet.h"

#include "domain.h"
#include "error.h"
#include "eos_model.h"
#include "macros.h"
#include "material.h"
#include "mesh.h"
#include "strength_model.h"
#include "update.h"
#include "universe.h"

#include <algorithm>
#include <cmath>
#include <format>
#include <print>

// -------------------------------------------------------------------------- //

using namespace KO_NS;

// -------------------------------------------------------------------------- //

Verlet::Verlet(KO *ko) : Integrate(ko) {}

// -------------------------------------------------------------------------- //

auto Verlet::run(double t_end, double dt_max) -> void
{
  setup();

  auto &t = update->_t;
  auto &cycle = update->_cycle;
  bool fixed_dt = (update->_dt > 0.0);

  double dt;
  if (fixed_dt) {
    dt = update->_dt;
  } else {
    dt = compute_dt(1e30);
  }

  auto report = [&]() {
    if (update->_report_interval <= 0) return;
    double max_p = 0.0, max_rho = 0.0, max_u = 0.0;
    for (int i = 0; i < mesh->n_zones(); ++i) {
      if (std::abs(mesh->p(i)) > max_p) max_p = std::abs(mesh->p(i));
      if (mesh->rho(i) > max_rho) max_rho = mesh->rho(i);
    }
    for (int i = 0; i < mesh->n_nodes(); ++i) {
      if (std::abs(mesh->u(i)) > max_u) max_u = std::abs(mesh->u(i));
    }
    std::print(universe->console(), "cycle={} t={:.6e} dt={:.6e} max_p={:.6e} max_rho={:.6e} max_u={:.6e}\n",
               cycle, t, dt, max_p, max_rho, max_u);
  };

  report();

  while (t < t_end) {
    if (dt_max > 0.0 && dt > dt_max) dt = dt_max;
    if (t + dt > t_end) dt = t_end - t;

    step(dt);

    cycle++;

    if (!fixed_dt) {
      dt = compute_dt(dt);
    }

    t += dt;

    if (cycle % update->_report_interval == 0) {
      report();
    }
  }

  report();
}

auto Verlet::setup() -> void
{
  if (update->_setup_done) return;

  fill_ics();

  mesh->compute_volumes();
  for (int i = 0; i < mesh->n_zones(); ++i) {
    mesh->zone_mass(i) = mesh->rho(i) * mesh->vol(i);
  }

  int nn = mesh->n_nodes();
  for (int i = 0; i < nn; ++i) mesh->mass(i) = 0.0;
  for (int i = 0; i < mesh->n_zones(); ++i) {
    double half = 0.5 * mesh->zone_mass(i);
    mesh->mass(i) += half;
    mesh->mass(i + 1) += half;
  }

  for (int i = 0; i < mesh->n_zones(); ++i) {
    int mat = mesh->zone_mat(i);
    if (mat < 0) continue;
    const std::string &eos_id = ko->material_list[mat].eos_id;
    auto it = ko->eos_models.find(eos_id);
    if (it == ko->eos_models.end()) continue;
    mesh->p(i) = it->second->pressure(mesh->rho(i), mesh->e(i));
    mesh->c(i) = it->second->sound_speed(mesh->rho(i), mesh->e(i));
    mesh->srr(i) = 0.0;
    mesh->stt(i) = 0.0;
    mesh->q(i) = 0.0;
  }

  mesh->compute_forces();

  double dt0 = compute_dt(1e30);
  for (int i = 0; i < nn; ++i) {
    mesh->u(i) -= 0.5 * dt0 * mesh->a(i);
  }

  update->_setup_done = true;
}

auto Verlet::step(double dt) -> void
{
  int nz = mesh->n_zones();
  int nn = mesh->n_nodes();
  int n_geom = domain->num_geom_dims();

  for (int i = 0; i < nn; ++i) {
    mesh->u(i) += dt * mesh->a(i);
  }

  mesh->apply_boundary();

  for (int i = 0; i < nn; ++i) {
    mesh->x(i) += dt * mesh->u(i);
  }

  mesh->compute_volumes();
  mesh->compute_density();

  for (int i = 0; i < nz; ++i) {
    int mat = mesh->zone_mat(i);
    if (mat < 0) continue;

    double dx = mesh->x(i + 1) - mesh->x(i);
    if (std::abs(dx) < 1e-30) dx = 1e-30;
    double du = mesh->u(i + 1) - mesh->u(i);
    double u_avg = 0.5 * (mesh->u(i) + mesh->u(i + 1));
    double x_avg = 0.5 * (mesh->x(i) + mesh->x(i + 1));
    double ur = (std::abs(x_avg) > 1e-30) ? u_avg / x_avg : 0.0;

    double deps_rr = dt * du / dx;
    double deps_tt = dt * ur;
    double deps_pp = (n_geom == 2) ? dt * ur : 0.0;
    double deps_v = deps_rr + static_cast<double>(n_geom) * deps_tt + (n_geom == 2 ? deps_tt : 0.0);

    double rho = mesh->rho(i);
    double dv = du / dx;
    if (dv < 0.0) {
      double q_val = rho * (_c1 * dx * dv) * (_c1 * dx * dv);
      if (_c2 > 0.0) {
        q_val += rho * _c2 * dx * mesh->c(i) * std::abs(dv);
      }
      mesh->q(i) = q_val;
    } else {
      mesh->q(i) = 0.0;
    }

    double dev_sum = mesh->srr(i) * deps_rr + mesh->stt(i) * deps_tt;
    if (n_geom == 2) {
      double spp = -(mesh->srr(i) + mesh->stt(i));
      dev_sum += spp * deps_pp;
    }

    double de_star = (-(mesh->p(i) + mesh->q(i)) * deps_v + dev_sum) / rho;
    double e_star = mesh->e(i) + de_star;
    if (e_star < 0.0) e_star = 1e-30;

    const std::string &eos_id = ko->material_list[mat].eos_id;
    auto eos_it = ko->eos_models.find(eos_id);
    if (eos_it == ko->eos_models.end()) continue;
    double p_star = eos_it->second->pressure(rho, e_star);
    double p_avg = 0.5 * (mesh->p(i) + p_star);
    double de = (-(p_avg + mesh->q(i)) * deps_v + dev_sum) / rho;
    mesh->e(i) += de;
    if (mesh->e(i) < 0.0) mesh->e(i) = 1e-30;
  }

  for (int i = 0; i < nz; ++i) {
    int mat = mesh->zone_mat(i);
    if (mat < 0) continue;
    const std::string &eos_id = ko->material_list[mat].eos_id;
    auto eos_it = ko->eos_models.find(eos_id);
    if (eos_it == ko->eos_models.end()) continue;
    mesh->p(i) = eos_it->second->pressure(mesh->rho(i), mesh->e(i));
    mesh->c(i) = eos_it->second->sound_speed(mesh->rho(i), mesh->e(i));
  }

  update_stress(dt);

  mesh->compute_forces();
}

auto Verlet::compute_dt(double dt_prev) -> double
{
  double dt = 1e30;
  double cfl = update->_cfl;

  for (int i = 0; i < mesh->n_zones(); ++i) {
    double dx = mesh->x(i + 1) - mesh->x(i);
    if (dx < 1e-30) continue;
    double du = mesh->u(i + 1) - mesh->u(i);
    double dv = du / dx;

    double c = std::max(mesh->c(i), 1e-10);
    double u_max = std::max(std::abs(mesh->u(i)), std::abs(mesh->u(i + 1)));

    double q_speed = 0.0;
    if (dv < 0.0 && mesh->q(i) > 0.0) {
      q_speed = 2.0 * std::sqrt(mesh->q(i) / std::max(mesh->rho(i), 1e-30));
    }

    double speed = c + u_max + q_speed;
    if (speed > 1e-30) {
      dt = std::min(dt, dx / speed);
    }
  }

  dt = cfl * dt;
  dt = std::min(dt, dt_prev * 1.10);
  dt = std::max(dt, 1e-30);
  return dt;
}

auto Verlet::fill_ics() -> void
{
  for (int i = 0; i < mesh->n_zones(); ++i) {
    int mat = mesh->zone_mat(i);
    if (mat < 0) continue;
    const std::string &eos_id = ko->material_list[mat].eos_id;
    auto it = ko->eos_models.find(eos_id);
    if (it == ko->eos_models.end()) continue;
    if (mesh->rho(i) == 0.0) {
      mesh->rho(i) = it->second->reference_density();
    }
  }
}

auto Verlet::update_stress(double dt) -> void
{
  int n_geom = domain->num_geom_dims();
  int nz = mesh->n_zones();

  for (int i = 0; i < nz; ++i) {
    int mat = mesh->zone_mat(i);
    if (mat < 0) continue;

    const std::string &sid = ko->material_list[mat].strength_id;
    if (sid.empty()) continue;
    auto sit = ko->strength_models.find(sid);
    if (sit == ko->strength_models.end()) continue;
    double mu = sit->second->shear_modulus();
    double Y  = sit->second->yield_stress(mesh->e(i), mesh->rho(i), mesh->p(i));
    if (mu <= 0.0 && Y <= 0.0) continue;

    double dx = mesh->x(i + 1) - mesh->x(i);
    if (std::abs(dx) < 1e-30) dx = 1e-30;
    double du = mesh->u(i + 1) - mesh->u(i);
    double u_avg = 0.5 * (mesh->u(i) + mesh->u(i + 1));
    double x_avg = 0.5 * (mesh->x(i) + mesh->x(i + 1));
    double ur = (std::abs(x_avg) > 1e-30) ? u_avg / x_avg : 0.0;

    double de_rr = dt * du / dx;
    double de_tt = dt * ur;
    double de_pp = (n_geom == 2) ? dt * ur : 0.0;
    double de_v = de_rr + static_cast<double>(n_geom) * de_tt + (n_geom == 2 ? de_tt : 0.0);

    double de_rr_dev = de_rr - de_v / 3.0;
    double de_tt_dev = de_tt - de_v / 3.0;
    double de_pp_dev = de_pp - de_v / 3.0;

    double srr_trial = mesh->srr(i) + 2.0 * mu * de_rr_dev;
    double stt_trial = mesh->stt(i) + 2.0 * mu * de_tt_dev;
    double spp_trial = -(srr_trial + stt_trial);

    double J2 = 0.5 * (srr_trial * srr_trial + stt_trial * stt_trial + spp_trial * spp_trial);
    double sigma_eff = std::sqrt(std::max(0.0, 3.0 * J2));

    if (sigma_eff > Y && sigma_eff > 1e-30) {
      double scale = Y / sigma_eff;
      mesh->srr(i) = srr_trial * scale;
      mesh->stt(i) = stt_trial * scale;
    } else {
      mesh->srr(i) = srr_trial;
      mesh->stt(i) = stt_trial;
    }
  }
}


