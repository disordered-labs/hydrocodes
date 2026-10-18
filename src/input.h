/* -----------------------------------------------------------------------------
   KO - Computer Simulation of Dynamic Phenomena

   See the README file in the top-level directory.
----------------------------------------------------------------------------- */

#ifndef INPUT_H
#define INPUT_H

#include "pointers.h"

#include <string>
#include <vector>

namespace KO_NS {

class Input : protected Pointers {

  public:

    Input(class KO *, int, char **);

  public:

    auto file() -> void;

  private:

    const std::string comments = "!#$";
    const std::string whitespace = " \t\f\v\n\r";

    std::string input_file;
    std::string command;

  private:

    int narg;
    std::vector<std::string> args;

    int echo_console;
    int echo_logfile;

    auto trim_comments(std::string &) -> void;
    auto trim_whitespace(std::string &) -> void;

    auto parse(std::string &) -> void;
    auto execute_command() -> void;

  private:

    //auto boundary() -> void;
    //auto geometry() -> void;

    auto echo() -> void;
    auto dynamics() -> void;
    auto material_cmd() -> void;
    //auto mesh_cmd() -> void;
    auto variable_cmd() -> void;
    auto model_eos() -> void;
    auto insert() -> void;
    auto dump() -> void;
    auto report() -> void;
    auto run_cmd() -> void;

};

} // namespace KO_NS

#endif

// -------------------------------------------------------------------------- //
