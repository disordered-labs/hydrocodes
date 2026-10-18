/* -----------------------------------------------------------------------------
   KO - Computer Simulation of Dynamic Phenomena

   See the README file in the top-level directory.
----------------------------------------------------------------------------- */

#ifndef TIMER_H
#define TIMER_H

#include "pointers.h"

namespace KO_NS {

class Timer : protected Pointers {

  public:

    Timer(class KO *ko) : Pointers(ko) {}

};

} // namespace KO_NS

#endif
