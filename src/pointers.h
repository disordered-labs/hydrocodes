/* -----------------------------------------------------------------------------
   KO - Computer Simulation of Dynamic Phenomena

   See the README file in the top-level directory.
----------------------------------------------------------------------------- */

#ifndef POINTERS_H
#define POINTERS_H

#include "ko.h"

namespace KO_NS {

class Pointers {

  public:

    Pointers(KO *ptr) :
      ko(ptr),
      error(ptr->error),
      universe(ptr->universe),
      input(ptr->input),
      timer(ptr->timer),
      domain(ptr->domain),
      mesh(ptr->mesh),
      update(ptr->update) {}

    Pointers() = delete;
    Pointers(const Pointers &) = default;
    Pointers(Pointers &&) = delete;
    Pointers &operator=(const Pointers &) = delete;
    Pointers &operator=(Pointers &&) = delete;

  protected:

    KO *ko;

    Error *&error;
    Universe *&universe;
    Input *&input;
    Timer *&timer;
    Domain *&domain;
    Mesh *&mesh;
    Update *&update;

};

} // namespace KO_NS

#endif

// -------------------------------------------------------------------------- //
