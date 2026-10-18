/* -----------------------------------------------------------------------------
   KO - Computer Simulation of Dynamic Phenomena

   See the README file in the top-level directory.
----------------------------------------------------------------------------- */

#ifndef VERLET_H
#define VERLET_H

#include "integrate.h"

namespace KO_NS {

class Verlet : public Integrate {

  public:

    Verlet(class KO *);
    ~Verlet() override = default;

    auto run(double t_end, double dt_max) -> void override;
    auto setup() -> void override;

  private:

    auto step(double dt) -> void;
    auto compute_dt(double dt_prev) -> double;
    auto fill_ics() -> void;
    auto update_stress(double dt) -> void;

    double _c1 = 1.0;
    double _c2 = 0.0;

};

} // namespace KO_NS

#endif

// -------------------------------------------------------------------------- //