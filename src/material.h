/* -----------------------------------------------------------------------------
   KO - Computer Simulation of Dynamic Phenomena

   See the README file in the top-level directory.
----------------------------------------------------------------------------- */

#ifndef MATERIAL_H
#define MATERIAL_H

#include <string>

namespace KO_NS {

struct MaterialData {
  int id;
  std::string eos_id;
  std::string strength_id;
};

} // namespace KO_NS

#endif

// -------------------------------------------------------------------------- //