/* -----------------------------------------------------------------------------
   KO - Computer Simulation of Dynamic Phenomena

   See the README file in the top-level directory.
----------------------------------------------------------------------------- */

#include "update.h"

#include "verlet.h"

// -------------------------------------------------------------------------- //

using namespace KO_NS;

// -------------------------------------------------------------------------- //

Update::Update(KO *ko) : Pointers(ko),
  _integrate(nullptr),
  _t(0.0), _dt(0.0), _cycle(0), _cfl(0.5), _setup_done(false), _report_interval(0)
{
  _integrate = new Verlet(ko);
}

Update::~Update()
{
  delete _integrate;
}
