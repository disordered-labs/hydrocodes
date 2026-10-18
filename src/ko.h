/* -----------------------------------------------------------------------------
   KO - Computer Simulation of Dynamic Phenomena

   See the README file in the top-level directory.
----------------------------------------------------------------------------- */

#ifndef KO_H
#define KO_H

#include "array.h"
#include "material.h"

#include <map>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

namespace KO_NS {

class EOSModel;
class StrengthModel;

class KO {

  public:

    class Error *error;
    class Universe *universe;
    class Input *input;
    class Timer *timer;
    class Domain *domain;
    class Mesh *mesh;
    class Update *update;

  public:

    std::map<std::string, std::unique_ptr<EOSModel>> eos_models;
    std::map<std::string, std::unique_ptr<StrengthModel>> strength_models;
    std::vector<MaterialData> material_list;
    std::map<std::string, int> material_name_to_idx;

  public:

    KO(int, char **);
    ~KO();

    KO() = delete;
    KO(const KO &) = delete;
    KO(KO &&) = delete;
    KO &operator=(const KO &) = delete;
    KO &operator=(KO &&) = delete;

  private:

    auto create() -> void;
    auto help(std::string_view) -> void;

};

} // namespace KO_NS

#endif

// -------------------------------------------------------------------------- //
