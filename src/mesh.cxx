/* -----------------------------------------------------------------------------
   KO - Computer Simulation of Dynamic Phenomena

   See the README file in the top-level directory.
----------------------------------------------------------------------------- */

#include "mesh.h"

#include "domain.h"
#include "error.h"
#include "macros.h"
#include "update.h"

#include <cmath>
#include <format>
#include <string>

// -------------------------------------------------------------------------- //

using namespace KO_NS;

// -------------------------------------------------------------------------- //

Mesh::Mesh(KO *ko) : Pointers(ko),
  _type(EULERIAN), _xmin(0.0), _xmax(1.0), _dx(0.0), _n_zones(0) {}

// -------------------------------------------------------------------------- //

auto Mesh::init(int n) -> void
{
  _n_zones = n;
  int nn = n + 1;

  _x.allocate(nn);
  _u.allocate(nn);
  _a.allocate(nn);
  _mass.allocate(nn);

  _vol.allocate(n);
  _zone_mass.allocate(n);
  _rho.allocate(n);
  _p.allocate(n);
  _q.allocate(n);
  _srr.allocate(n);
  _stt.allocate(n);
  _e.allocate(n);
  _c.allocate(n);

  _zone_mat.allocate(n);

  for (int i = 0; i < nn; ++i) {
    _x[i] = _xmin + (_xmax - _xmin) * static_cast<double>(i) / static_cast<double>(n);
    _u[i] = 0.0;
    _a[i] = 0.0;
    _mass[i] = 0.0;
  }

  for (int i = 0; i < n; ++i) {
    _vol[i] = 0.0;
    _zone_mass[i] = 0.0;
    _rho[i] = 0.0;
    _p[i] = 0.0;
    _q[i] = 0.0;
    _srr[i] = 0.0;
    _stt[i] = 0.0;
    _e[i] = 0.0;
    _c[i] = 0.0;
    _zone_mat[i] = -1;
  }
}

// -------------------------------------------------------------------------- //

auto Mesh::set_mesh(int narg, const std::vector<std::string> &args) -> void
{
  double xmin = 0.0;
  double xmax = 1.0;
  int elements = 0;
  double dx = 0.0;
  bool elements_set = false;
  bool dx_set = false;

  if (narg < 1) {
    error->fatal(FLERR, "Mesh requires a mesh type (eulerian or lagrangian)");
  }

  MESH_TYPE type;
  if (args[0] == "eulerian") {
    type = EULERIAN;
  } else if (args[0] == "lagrangian") {
    type = LAGRANGIAN;
  } else {
    error->fatal(FLERR, std::format(R"(Unknown mesh type "{}")", args[0]));
  }

  int iarg = 1;
  while (iarg < narg) {
    const std::string &key = args[iarg];
    if (key == "xmin") {
      if (iarg + 1 >= narg) error->fatal(FLERR, "Mesh 'xmin' requires a value");
      xmin = std::stod(args[iarg + 1]);
      iarg += 2;
    } else if (key == "xmax") {
      if (iarg + 1 >= narg) error->fatal(FLERR, "Mesh 'xmax' requires a value");
      xmax = std::stod(args[iarg + 1]);
      iarg += 2;
    } else if (key == "elements") {
      if (iarg + 1 >= narg) error->fatal(FLERR, "Mesh 'elements' requires a value");
      elements = std::stoi(args[iarg + 1]);
      elements_set = true;
      iarg += 2;
    } else if (key == "dx") {
      if (iarg + 1 >= narg) error->fatal(FLERR, "Mesh 'dx' requires a value");
      dx = std::stod(args[iarg + 1]);
      dx_set = true;
      iarg += 2;
    } else {
      error->fatal(FLERR, std::format(R"(Unknown mesh keyword "{}")", key));
    }
  }

  if (elements_set && dx_set) {
    error->fatal(FLERR, "Specify either 'elements' or 'dx', not both");
  }
  if (!elements_set && !dx_set) {
    error->fatal(FLERR, "Mesh requires 'elements' or 'dx'");
  }
  if (xmax <= xmin) {
    error->fatal(FLERR, "Mesh requires xmax > xmin");
  }
  if (dx_set && dx <= 0.0) {
    error->fatal(FLERR, "Mesh 'dx' must be positive");
  }

  int n = elements_set ? elements
                       : static_cast<int>(std::lround((xmax - xmin) / dx));
  if (n < 1) {
    error->fatal(FLERR, "Mesh requires at least one element");
  }

  set_type(type);
  set_xmin(xmin);
  set_xmax(xmax);
  _dx = (xmax - xmin) / static_cast<double>(n);
  init(n);

  update->invalidate_setup();
}

// -------------------------------------------------------------------------- //

auto Mesh::compute_volumes() -> void
{
  for (int i = 0; i < _n_zones; ++i) {
    _vol[i] = domain->volume(_x[i], _x[i + 1]);
    if (_vol[i] <= 0.0) _vol[i] = 1e-30;
  }
}

// -------------------------------------------------------------------------- //

auto Mesh::compute_density() -> void
{
  for (int i = 0; i < _n_zones; ++i) {
    if (_vol[i] > 0.0) {
      _rho[i] = _zone_mass[i] / _vol[i];
    }
  }
}

// -------------------------------------------------------------------------- //

auto Mesh::compute_forces() -> void
{
  int n_geom = domain->num_geom_dims();

  for (int i = 0; i < n_nodes(); ++i) {
    _a[i] = 0.0;
  }

  for (int i = 0; i < _n_zones; ++i) {
    double A_left  = domain->area(_x[i]);
    double A_right = domain->area(_x[i + 1]);

    double sigma_rr = -(_p[i] + _q[i]) + _srr[i];
    double sigma_tt = -(_p[i]) + _stt[i];

    _a[i]     += A_left  * sigma_rr;
    _a[i + 1] -= A_right * sigma_rr;

    if (n_geom > 0) {
      double dA = A_right - A_left;
      double f_hoop = -sigma_tt * dA;
      _a[i]     += 0.5 * f_hoop;
      _a[i + 1] += 0.5 * f_hoop;
    }
  }

  for (int i = 0; i < n_nodes(); ++i) {
    if (_mass[i] > 0.0) {
      _a[i] /= _mass[i];
    }
  }
}

// -------------------------------------------------------------------------- //

auto Mesh::apply_boundary() -> void
{
  if (domain->xmin() == Domain::reflective) {
    set_u(0, 0.0);
  }
  if (domain->xmax() == Domain::reflective) {
    set_u(n_nodes() - 1, 0.0);
  }
}

// -------------------------------------------------------------------------- //
