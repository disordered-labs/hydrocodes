/* -----------------------------------------------------------------------------
   KO - Computer Simulation of Dynamic Phenomena

   See the README file in the top-level directory.
----------------------------------------------------------------------------- */

#ifndef EOS_MODEL_H
#define EOS_MODEL_H

#include "pointers.h"

#include <functional>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace KO_NS {

class EOSModel : protected Pointers {

  public:

    EOSModel(KO *ko) : Pointers(ko) {}
    virtual ~EOSModel() = default;

    virtual auto pressure(double rho, double e) -> double = 0;
    virtual auto sound_speed(double rho, double e) -> double = 0;
    virtual auto reference_density() -> double = 0;

};

using EOSCreator = std::function<EOSModel*(KO *, const std::vector<std::string> &, int &)>;

auto eos_registry() -> std::map<std::string, EOSCreator> &;

class MieGruneisen : public EOSModel {

  public:

    MieGruneisen(KO *, const std::vector<std::string> &, int &);
    ~MieGruneisen() override = default;

    auto pressure(double rho, double e) -> double override;
    auto sound_speed(double rho, double e) -> double override;
    auto reference_density() -> double override { return _rho0; }

  private:

    double _rho0;
    double _c0;
    double _Gamma0;
    double _s;

};

class IdealGas : public EOSModel {

  public:

    IdealGas(KO *, const std::vector<std::string> &, int &);
    ~IdealGas() override = default;

    auto pressure(double rho, double e) -> double override;
    auto sound_speed(double rho, double e) -> double override;
    auto reference_density() -> double override { return _rho0; }

  private:

    double _rho0;
    double _gamma;

};

} // namespace KO_NS

#endif

// -------------------------------------------------------------------------- //