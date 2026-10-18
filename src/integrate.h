/* -----------------------------------------------------------------------------
   KO - Computer Simulation of Dynamic Phenomena

   See the README file in the top-level directory.
----------------------------------------------------------------------------- */

#ifndef INTEGRATE_H
#define INTEGRATE_H

#include "pointers.h"

namespace KO_NS {

class Integrate : protected Pointers {

  public:

    Integrate(class KO *);
    virtual ~Integrate() = default;

    virtual auto run(double t_end, double dt_max) -> void = 0;
    virtual auto setup() -> void = 0;
    virtual auto cleanup() -> void {}

};

} // namespace KO_NS

#endif

// -------------------------------------------------------------------------- //