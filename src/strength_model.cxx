/* -----------------------------------------------------------------------------
   KO - Computer Simulation of Dynamic Phenomena

   See the README file in the top-level directory.
----------------------------------------------------------------------------- */

#include "strength_model.h"

#include "error.h"
#include "macros.h"

#include <format>

// -------------------------------------------------------------------------- //

using namespace KO_NS;

// -------------------------------------------------------------------------- //

auto KO_NS::strength_registry() -> std::map<std::string, StrengthCreator> &
{
  static std::map<std::string, StrengthCreator> reg;
  return reg;
}

namespace {

bool _reg_ep = []{
  strength_registry()["elastic_plastic"] = [](KO *ko, const std::vector<std::string> &args, int &iarg) -> StrengthModel* {
    return new ElasticPlastic(ko, args, iarg);
  };
  return true;
}();

} // anonymous namespace

ElasticPlastic::ElasticPlastic(KO *ko, const std::vector<std::string> &args, int &iarg) :
  StrengthModel(ko)
{
  int narg = static_cast<int>(args.size());
  while (iarg < narg) {
    const std::string &key = args[iarg];
    if (key == "shear_modulus") {
      if (iarg + 1 >= narg) error->fatal(FLERR, "elastic_plastic 'shear_modulus' requires a value");
      _shear_modulus = std::stod(args[iarg + 1]);
      iarg += 2;
    } else if (key == "yield_stress") {
      if (iarg + 1 >= narg) error->fatal(FLERR, "elastic_plastic 'yield_stress' requires a value");
      _Y = std::stod(args[iarg + 1]);
      iarg += 2;
    } else {
      error->fatal(FLERR, std::format(R"(Unknown elastic_plastic keyword "{}")", key));
    }
  }
}
