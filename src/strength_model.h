/* -----------------------------------------------------------------------------
   KO - Computer Simulation of Dynamic Phenomena

   See the README file in the top-level directory.
----------------------------------------------------------------------------- */

#ifndef STRENGTH_MODEL_H
#define STRENGTH_MODEL_H

#include "pointers.h"

#include <functional>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace KO_NS {

class StrengthModel : protected Pointers {

  public:

    StrengthModel(KO *ko) : Pointers(ko) {}
    virtual ~StrengthModel() = default;

    virtual auto shear_modulus() const -> double { return 0.0; }
    virtual auto yield_stress(double e, double rho, double p) -> double = 0;

};

using StrengthCreator = std::function<StrengthModel*(KO *, const std::vector<std::string> &, int &)>;

auto strength_registry() -> std::map<std::string, StrengthCreator> &;

class ElasticPlastic : public StrengthModel {

  public:

    ElasticPlastic(KO *, const std::vector<std::string> &, int &);
    ~ElasticPlastic() override = default;

    auto shear_modulus() const -> double override { return _shear_modulus; }
    auto yield_stress(double, double, double) -> double override { return _Y; }

  private:

    double _shear_modulus = 0.0;
    double _Y = 0.0;

};

} // namespace KO_NS

#endif
