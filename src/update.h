/* -----------------------------------------------------------------------------
   KO - Computer Simulation of Dynamic Phenomena

   See the README file in the top-level directory.
----------------------------------------------------------------------------- */

#ifndef UPDATE_H
#define UPDATE_H

#include "pointers.h"

namespace KO_NS {

class Integrate;

class Update : protected Pointers {

  public:

    Update(class KO *);
    ~Update();

    auto invalidate_setup() -> void { _setup_done = false; }

  public:

    Integrate *_integrate;

    double _t;
    double _dt;
    int _cycle;
    double _cfl;
    bool _setup_done;
    int _report_interval;

};

} // namespace KO_NS

#endif

// -------------------------------------------------------------------------- //