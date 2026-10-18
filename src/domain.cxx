/* -----------------------------------------------------------------------------
   KO - Computer Simulation of Dynamic Phenomena

   See the README file in the top-level directory.
----------------------------------------------------------------------------- */

#include "domain.h"

#include "error.h"
#include "macros.h"
#include "mesh.h"
#include "update.h"

#include <cmath>
#include <format>

// -------------------------------------------------------------------------- //

using namespace KO_NS;

// -------------------------------------------------------------------------- //

Domain::Domain(KO *ko) : Pointers(ko),
  geometry(ONE_D_CARTESIAN), _xmin(reflective), _xmax(reflective)
{
  dimensions = ONE_D;
}

// -------------------------------------------------------------------------- //

auto Domain::set_boundary(int narg, std::vector<std::string> args) -> void
{
  int iarg = 0;

  while (iarg + 1 < narg) {
    const std::string &side = args[iarg];
    const std::string &type = args[iarg + 1];

    Type t;
    if (type == "reflective") t = reflective;
    else if (type == "transmitting") t = transmitting;
    else error->fatal(FLERR, std::format(R"(Unknown boundary type "{}")", type));

    if (side == "xmin") set_xmin(t);
    else if (side == "xmax") set_xmax(t);
    else error->fatal(FLERR, std::format(R"(Unknown boundary side "{}")", side));

    iarg += 2;
  }

  update->invalidate_setup();
}

// -------------------------------------------------------------------------- //

auto Domain::set_geometry(int narg, std::vector<std::string> args) -> void
{
  int i;
  bool dimensions_set, coordinates_set, geometry_set;
  std::string arg;

  if (narg != 2) {
    error->fatal(FLERR, "geometry command expects exactly two arguments");
  }

  // Parse command arguments

  coordinates_set = false;
  dimensions_set = false;
  geometry_set = false;

  for (i = 0; i < narg; i++) {
    arg = args[i];
    if (arg == "1d") {
      if (dimensions_set) {
        error->fatal(FLERR, "multiple dimensions specified");
      }
      dimensions = ONE_D;
      dimensions_set = true;
    } else if (arg == "2d") {
      if (dimensions_set) {
        error->fatal(FLERR, "multiple dimensions specified");
      }
      dimensions = TWO_D;
      dimensions_set = true;
    } else if (arg == "3d") {
      if (dimensions_set) {
        error->fatal(FLERR, "multiple dimensions specified");
      }
      dimensions = THREE_D;
      dimensions_set = true;
    } else if (arg == "cartesian") {
      if (coordinates_set) {
        error->fatal(FLERR, "multiple coordinates specified");
      }
      coordinates = CARTESIAN;
      coordinates_set = true;
    } else if (arg == "cylindrical") {
      if (coordinates_set) {
        error->fatal(FLERR, "multiple coordinates specified");
      }
      coordinates = CYLINDRICAL;
      coordinates_set = true;
    } else if (arg == "spherical") {
      if (coordinates_set) {
        error->fatal(FLERR, "multiple coordinates specified");
      }
      coordinates = SPHERICAL;
      coordinates_set = true;
    } else {
      error->fatal(FLERR, "unknown geometry argument: " + arg);
    }
  }

  if (!dimensions_set || !coordinates_set) {
    error->fatal(FLERR, "geometry command requires a dimension and a coordinate system");
  }

  // Validate allowed combinations

  if (dimensions == TWO_D && coordinates == SPHERICAL) {
    error->fatal(FLERR, "spherical coordinates not supported in 2D");
  }
  if (dimensions == THREE_D && coordinates != CARTESIAN) {
    error->fatal(FLERR, "only cartesian coordinates in 3D");
  }

  // Assign single geometry tag

  if (dimensions == ONE_D) {
    if (coordinates == CARTESIAN) {
      geometry = ONE_D_CARTESIAN;
    } else if (coordinates == CYLINDRICAL) {
      geometry = ONE_D_CYLINDRICAL;
    } else if (coordinates == SPHERICAL) {
      geometry = ONE_D_SPHERICAL;
    }
  } else if (dimensions == TWO_D) {
    if (coordinates == CARTESIAN) {
      geometry = TWO_D_CARTESIAN;
    } else if (coordinates == CYLINDRICAL) {
      geometry = TWO_D_CYLINDRICAL;
    }
  } else if (dimensions == THREE_D) {
    if (coordinates == CARTESIAN) {
      geometry = THREE_D_CARTESIAN;
    }
  }
  geometry_set = true;
}

// -------------------------------------------------------------------------- //

auto Domain::get_coordinates() -> int
{
  return coordinates;
}

// -------------------------------------------------------------------------- //

auto Domain::get_dimensions() -> int
{
  return dimensions;
}

// -------------------------------------------------------------------------- //

auto Domain::get_geometry() -> int
{
  return geometry;
}

// -------------------------------------------------------------------------- //

auto Domain::area(double x) const -> double
{
  switch (geometry) {
    case ONE_D_CARTESIAN:      return 1.0;
    case ONE_D_CYLINDRICAL: return 2.0 * M_PI * x;
    case ONE_D_SPHERICAL:   return 4.0 * M_PI * x * x;
  }
  return 1.0;
}

// -------------------------------------------------------------------------- //

auto Domain::volume(double xl, double xr) const -> double
{
  switch (geometry) {
    case ONE_D_CARTESIAN:
      return xr - xl;
    case ONE_D_CYLINDRICAL:
      return M_PI * (xr * xr - xl * xl);
    case ONE_D_SPHERICAL:
      return (4.0 / 3.0) * M_PI * (xr * xr * xr - xl * xl * xl);
  }
  return xr - xl;
}

// -------------------------------------------------------------------------- //

auto Domain::symmetry_factor(double x) const -> double
{
  if (geometry == ONE_D_CARTESIAN) return 0.0;
  if (std::abs(x) < 1e-30) return 0.0;
  return static_cast<double>(geometry) / x;
}

// -------------------------------------------------------------------------- //