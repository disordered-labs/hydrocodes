/* -----------------------------------------------------------------------------
   KO - Computer Simulation of Dynamic Phenomena

   See the README file in the top-level directory.
----------------------------------------------------------------------------- */

#include "input.h"

#include "domain.h"
#include "error.h"
#include "eos_model.h"
#include "integrate.h"
#include "macros.h"
#include "material.h"
#include "mesh.h"
#include "strength_model.h"
#include "timer.h"
#include "universe.h"
#include "update.h"

#include <format>
#include <fstream>
#include <print>
#include <sstream>
#include <string>

// -------------------------------------------------------------------------- //

using namespace KO_NS;

// -------------------------------------------------------------------------- //


/* --------------------------------------------------------------------------
   Special member functions
   -------------------------------------------------------------------------- */


// -------------------------------------------------------------------------- //

Input::Input(KO *ko, int argc, char **argv) : Pointers(ko)
{
  std::string option;
  int iarg, shift;

  echo_console = 0;
  echo_logfile = 1;

  iarg = 1;
  while (iarg < argc) {
    option = argv[iarg];
    if (option == "-e" || option == "--echo") {
      shift = 2;
      args.clear();
      args.push_back(argv[iarg+1]);
      echo();
      args.clear();
      iarg += shift;
    } else if (option == "-i" || option == "--input") {
      shift = 2;
      input_file = argv[iarg+1];
      iarg += shift;
    } else {
      iarg += 1;
    }
  }
}

// -------------------------------------------------------------------------- //


/* --------------------------------------------------------------------------
   Public functions
   -------------------------------------------------------------------------- */


// -------------------------------------------------------------------------- //

auto Input::file() -> void
{
  std::ifstream stream;
  std::string line, next_line;

  stream.open(input_file);
  if (!stream.is_open()) {
    error->fatal(FLERR, std::format(R"(Could not open the input file "{}")", input_file));
  }

  while (std::getline(stream, line)) {
    trim_comments(line);
    trim_whitespace(line);
    if (line.empty()) continue;

    while (!line.empty() && line.back() == '&') {
      line.pop_back();
      if (!std::getline(stream, next_line)) break;
      trim_comments(next_line);
      trim_whitespace(next_line);
      line.append(" ").append(next_line);
    }

    if (echo_console && universe->console()) {
      std::print(universe->console(), "{}\n", line);
    }
    if (echo_logfile && universe->logfile()) {
      std::print(universe->logfile(), "{}\n", line);
    }

    parse(line);
    if (command.empty()) continue;
    execute_command();
  }

  stream.close();
}

// -------------------------------------------------------------------------- //


/* --------------------------------------------------------------------------
   Private functions
   -------------------------------------------------------------------------- */


// -------------------------------------------------------------------------- //

auto Input::trim_comments(std::string &line) -> void
{
  size_t pos = line.find_first_of(comments);
  if (pos != std::string::npos) line.erase(pos);
}

// -------------------------------------------------------------------------- //

auto Input::trim_whitespace(std::string &line) -> void
{
  size_t beg = line.find_first_not_of(whitespace);
  size_t end = line.find_last_not_of(whitespace);
  if (beg != std::string::npos && end != std::string::npos) {
    line.erase(0, beg);
    line.erase(end - beg + 1);
  } else {
    line.clear();
  }
}

// -------------------------------------------------------------------------- //

auto Input::parse(std::string &line) -> void
{
  std::string token;
  std::stringstream stream(line);

  command.clear();
  args.clear();

  if (stream >> command) {
    while (stream >> token) {
      args.push_back(token);
    }
    narg = static_cast<int>(args.size());
  } else {
    error->fatal(FLERR, std::format(R"(Could not parse the line "{}")", line));
  }
}

// -------------------------------------------------------------------------- //

auto Input::execute_command() -> void
{
  if (command == "boundary") {
    domain->set_boundary(narg, args);
  }
  else if (command == "dump") dump();
  else if (command == "dynamics") dynamics();
  else if (command == "geometry") {
    domain->set_geometry(narg, args);
  }
  else if (command == "insert") insert();
  else if (command == "material") material_cmd();
  else if (command == "mesh") {
    mesh->set_mesh(narg, args);
  }
  else if (command == "model") model_eos();
  else if (command == "report") report();
  else if (command == "run") run_cmd();
  else if (command == "variable") { variable_cmd();
  } else {
    error->fatal(FLERR, std::format(R"(Unknown command "{}")", command));
  }
}

// -------------------------------------------------------------------------- //


/* --------------------------------------------------------------------------
   Command handlers
   -------------------------------------------------------------------------- */


// -------------------------------------------------------------------------- //

auto Input::echo() -> void
{
  if (narg != 1) {
    error->fatal(FLERR, "Echo command expects exactly one argument");
  }

  if (args[0] == "both") {
    echo_console = 1;
    echo_logfile = 1;
  } else if (args[0] == "console") {
    echo_console = 1;
    echo_logfile = 0;
  } else if (args[0] == "logfile") {
    echo_console = 0;
    echo_logfile = 1;
  } else if (args[0] == "none") {
    echo_console = 0;
    echo_logfile = 0;
  } else {
    error->fatal(FLERR, std::format(R"(Unknown echo keyword "{}")", args[0]));
  }
}

// -------------------------------------------------------------------------- //

auto Input::dynamics() -> void
{
}

// -------------------------------------------------------------------------- //

//auto Input::mesh_cmd() -> void
//{
//  mesh->set_mesh(narg, args);
//}

// -------------------------------------------------------------------------- //

auto Input::material_cmd() -> void
{
  MaterialData mat;
  std::string mat_name;
  int iarg = 0;
  int narg = static_cast<int>(args.size());

  while (iarg < narg) {
    const std::string &key = args[iarg];
    if (key == "id") {
      if (iarg + 1 >= narg) error->fatal(FLERR, "Material 'id' requires a value");
      mat.id = ko->material_list.size();
      mat_name = args[iarg + 1];
      iarg += 2;
    } else if (key == "eos") {
      if (iarg + 1 >= narg) error->fatal(FLERR, "Material 'eos' requires a value");
      mat.eos_id = args[iarg + 1];
      iarg += 2;
    } else if (key == "strength") {
      if (iarg + 1 >= narg) error->fatal(FLERR, "Material 'strength' requires a value");
      mat.strength_id = args[iarg + 1];
      iarg += 2;
    } else {
      error->fatal(FLERR, std::format(R"(Unknown material keyword "{}")", key));
    }
  }

  ko->material_list.push_back(mat);
  if (!mat_name.empty()) {
    ko->material_name_to_idx[mat_name] = mat.id;
  }
  update->invalidate_setup();
}

// -------------------------------------------------------------------------- //

auto Input::variable_cmd() -> void
{
  int iarg = 0;
  int narg = static_cast<int>(args.size());

  while (iarg < narg) {
    const std::string &key = args[iarg];
    if (key == "dt") {
      if (iarg + 1 >= narg) error->fatal(FLERR, "Variable 'dt' requires a value");
      update->_dt = std::stod(args[iarg + 1]);
      iarg += 2;
    } else if (key == "cfl") {
      if (iarg + 1 >= narg) error->fatal(FLERR, "Variable 'cfl' requires a value");
      update->_cfl = std::stod(args[iarg + 1]);
      iarg += 2;
    } else {
      error->fatal(FLERR, std::format(R"(Unknown variable keyword "{}")", key));
    }
  }

  update->invalidate_setup();
}

// -------------------------------------------------------------------------- //

auto Input::model_eos() -> void
{
  int iarg = 0;
  int narg = static_cast<int>(args.size());

  std::string kind;
  std::string model_type;
  std::string model_id;

  while (iarg < narg) {
    const std::string &key = args[iarg];
    if (key == "eos" || key == "strength") {
      kind = key;
      if (iarg + 1 >= narg) error->fatal(FLERR, std::format(R"(Model '{}' requires a type)", key));
      model_type = args[iarg + 1];
      iarg += 2;
    } else if (key == "id") {
      if (iarg + 1 >= narg) error->fatal(FLERR, "Model 'id' requires a value");
      model_id = args[iarg + 1];
      iarg += 2;
    } else {
      break;
    }
  }

  if (kind == "eos") {
    auto &reg = eos_registry();
    auto it = reg.find(model_type);
    if (it == reg.end()) {
      error->fatal(FLERR, std::format(R"(Unknown model type "{}")", model_type));
    }
    ko->eos_models[model_id] = std::unique_ptr<EOSModel>(it->second(ko, args, iarg));
  } else if (kind == "strength") {
    auto &reg = strength_registry();
    auto it = reg.find(model_type);
    if (it == reg.end()) {
      error->fatal(FLERR, std::format(R"(Unknown model type "{}")", model_type));
    }
    ko->strength_models[model_id] = std::unique_ptr<StrengthModel>(it->second(ko, args, iarg));
  }

  update->invalidate_setup();
}

// -------------------------------------------------------------------------- //

auto Input::insert() -> void
{
  int mat_idx = -1;
  double xmin = -1e30;
  double xmax = 1e30;
  double xvelocity = 0.0;

  int iarg = 0;
  int narg = static_cast<int>(args.size());

  while (iarg < narg) {
    const std::string &key = args[iarg];
    if (key == "material") {
      if (iarg + 1 >= narg) error->fatal(FLERR, "Insert 'material' requires a value");
      auto it = ko->material_name_to_idx.find(args[iarg + 1]);
      if (it == ko->material_name_to_idx.end()) {
        error->fatal(FLERR, std::format(R"(Unknown material "{}")", args[iarg + 1]));
      }
      mat_idx = it->second;
      iarg += 2;
    } else if (key == "xmin") {
      if (iarg + 1 >= narg) error->fatal(FLERR, "Insert 'xmin' requires a value");
      xmin = std::stod(args[iarg + 1]);
      iarg += 2;
    } else if (key == "xmax") {
      if (iarg + 1 >= narg) error->fatal(FLERR, "Insert 'xmax' requires a value");
      xmax = std::stod(args[iarg + 1]);
      iarg += 2;
    } else if (key == "xvelocity") {
      if (iarg + 1 >= narg) error->fatal(FLERR, "Insert 'xvelocity' requires a value");
      xvelocity = std::stod(args[iarg + 1]);
      iarg += 2;
    } else {
      error->fatal(FLERR, std::format(R"(Unknown insert keyword "{}")", key));
    }
  }

  for (int i = 0; i < ko->mesh->n_zones(); ++i) {
    double xc = 0.5 * (ko->mesh->x(i) + ko->mesh->x(i + 1));
    if (xc >= xmin && xc <= xmax) {
      ko->mesh->set_zone_mat(i, mat_idx);
    }
  }

  for (int i = 0; i < ko->mesh->n_nodes(); ++i) {
    if (ko->mesh->x(i) >= xmin && ko->mesh->x(i) <= xmax) {
      ko->mesh->set_u(i, xvelocity);
    }
  }

  update->invalidate_setup();
}

// -------------------------------------------------------------------------- //

auto Input::dump() -> void
{
  update->invalidate_setup();
}

// -------------------------------------------------------------------------- //

auto Input::report() -> void
{
  if (args.size() < 2) {
    error->fatal(FLERR, "Report command expects at least two arguments");
  }
  if (args[0] == "interval") {
    update->_report_interval = std::stoi(args[1]);
  } else {
    error->fatal(FLERR, std::format(R"(Unknown report keyword "{}")", args[0]));
  }
  update->invalidate_setup();
}

// -------------------------------------------------------------------------- //

auto Input::run_cmd() -> void
{
  if (args.size() < 1) {
    error->fatal(FLERR, "Run command expects at least one argument");
  }

  double t_end = std::stod(args[0]);
  double dt_max = 0.0;

  if (args.size() >= 2) {
    dt_max = std::stod(args[1]);
  }

  update->_integrate->run(t_end, dt_max);
}

// -------------------------------------------------------------------------- //
