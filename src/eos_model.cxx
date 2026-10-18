/* -----------------------------------------------------------------------------
   KO - Computer Simulation of Dynamic Phenomena

   See the README file in the top-level directory.
----------------------------------------------------------------------------- */

#include "eos_model.h"

#include "error.h"
#include "macros.h"

#include <cmath>
#include <format>

// -------------------------------------------------------------------------- //

using namespace KO_NS;

// -------------------------------------------------------------------------- //

auto KO_NS::eos_registry() -> std::map<std::string, EOSCreator> &
{
  static std::map<std::string, EOSCreator> reg;
  return reg;
}

namespace {

bool _reg_mg = []{
  eos_registry()["mie_gruneisen"] = [](KO *ko, const std::vector<std::string> &args, int &iarg) -> EOSModel* {
    return new MieGruneisen(ko, args, iarg);
  };
  return true;
}();

bool _reg_ig = []{
  eos_registry()["ideal_gas"] = [](KO *ko, const std::vector<std::string> &args, int &iarg) -> EOSModel* {
    return new IdealGas(ko, args, iarg);
  };
  return true;
}();

} // anonymous namespace

MieGruneisen::MieGruneisen(KO *ko, const std::vector<std::string> &args, int &iarg) :
  EOSModel(ko), _rho0(0.0), _c0(0.0), _Gamma0(0.0), _s(0.0)
{
  int narg = static_cast<int>(args.size());
  while (iarg < narg) {
    const std::string &key = args[iarg];
    if (key == "rho0") {
      if (iarg + 1 >= narg) error->fatal(FLERR, "mie_gruneisen 'rho0' requires a value");
      _rho0 = std::stod(args[iarg + 1]);
      iarg += 2;
    } else if (key == "c0") {
      if (iarg + 1 >= narg) error->fatal(FLERR, "mie_gruneisen 'c0' requires a value");
      _c0 = std::stod(args[iarg + 1]);
      iarg += 2;
    } else if (key == "gamma") {
      if (iarg + 1 >= narg) error->fatal(FLERR, "mie_gruneisen 'gamma' requires a value");
      _Gamma0 = std::stod(args[iarg + 1]);
      iarg += 2;
    } else if (key == "s") {
      if (iarg + 1 >= narg) error->fatal(FLERR, "mie_gruneisen 's' requires a value");
      _s = std::stod(args[iarg + 1]);
      iarg += 2;
    } else {
      error->fatal(FLERR, std::format(R"(Unknown mie_gruneisen keyword "{}")", key));
    }
  }
}

auto MieGruneisen::pressure(double rho, double e) -> double
{
  double eta = 1.0 - _rho0 / rho;

  if (eta <= 0.0) {
    double Gamma = _Gamma0 * _rho0 / rho;
    double p = Gamma * rho * e;
    return std::max(p, 0.0);
  }

  double denom = 1.0 - _s * eta;
  if (denom < 1e-10) denom = 1e-10;
  double pH = _rho0 * _c0 * _c0 * eta / (denom * denom);
  double eH = 0.5 * pH * eta / _rho0;
  double Gamma = _Gamma0 * _rho0 / rho;
  double p = pH + Gamma * rho * (e - eH);
  return std::max(p, 0.0);
}

auto MieGruneisen::sound_speed(double rho, double e) -> double
{
  double eps = 1e-8;
  double p = pressure(rho, e);

  double drho = std::max(eps * rho, 1e-30);
  double p_plus = pressure(rho + drho, e);
  double dp_drho = (p_plus - p) / drho;

  double de = std::max(eps * std::abs(e), 1e-30);
  double p_e_plus = pressure(rho, e + de);
  double dp_de = (p_e_plus - p) / de;

  double c2 = dp_drho + p / (rho * rho) * dp_de;
  return std::sqrt(std::max(c2, 1e-30));
}

IdealGas::IdealGas(KO *ko, const std::vector<std::string> &args, int &iarg) :
  EOSModel(ko), _rho0(1.0), _gamma(1.4)
{
  int narg = static_cast<int>(args.size());
  while (iarg < narg) {
    const std::string &key = args[iarg];
    if (key == "rho0") {
      if (iarg + 1 >= narg) error->fatal(FLERR, "ideal_gas 'rho0' requires a value");
      _rho0 = std::stod(args[iarg + 1]);
      iarg += 2;
    } else if (key == "gamma") {
      if (iarg + 1 >= narg) error->fatal(FLERR, "ideal_gas 'gamma' requires a value");
      _gamma = std::stod(args[iarg + 1]);
      iarg += 2;
    } else {
      error->fatal(FLERR, std::format(R"(Unknown ideal_gas keyword "{}")", key));
    }
  }
}

auto IdealGas::pressure(double rho, double e) -> double
{
  return (_gamma - 1.0) * rho * e;
}

auto IdealGas::sound_speed(double rho, double e) -> double
{
  double p = (_gamma - 1.0) * rho * e;
  if (rho < 1e-30) return 0.0;
  double c2 = _gamma * p / rho;
  return std::sqrt(std::max(c2, 1e-30));
}
