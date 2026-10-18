/* -----------------------------------------------------------------------------
   KO - Computer Simulation of Dynamic Phenomena

   See the README file in the top-level directory.
----------------------------------------------------------------------------- */

#ifndef DOMAIN_H
#define DOMAIN_H

#include "pointers.h"

namespace KO_NS {

class Domain : protected Pointers {

  public:

    enum DIMENSIONS {
      ONE_D = 1,
      TWO_D,
      THREE_D
    };

    enum COORDINATES {
      CARTESIAN = 1,
      CYLINDRICAL,
      SPHERICAL
    };

    enum GEOMETRY {
      ONE_D_CARTESIAN = 1,
      ONE_D_CYLINDRICAL,
      ONE_D_SPHERICAL,
      TWO_D_CARTESIAN,
      TWO_D_CYLINDRICAL,
      THREE_D_CARTESIAN
    };

  public:

    Domain(class KO *);

  public:

    auto set_boundary(int, std::vector<std::string>) -> void;
    auto set_geometry(int, std::vector<std::string>) -> void;

    auto get_coordinates() -> int;
    auto get_dimensions() -> int;
    auto get_geometry() -> int;

  private:

    int coordinates;
    int dimensions;
    int geometry;

  public:

    auto num_geom_dims() const -> int { return static_cast<int>(geometry); }

    auto area(double x) const -> double;
    auto volume(double xl, double xr) const -> double;
    auto symmetry_factor(double x) const -> double;

  public:

    enum Type { reflective, transmitting };

    auto set_xmin(Type t) -> void { _xmin = t; }
    auto set_xmax(Type t) -> void { _xmax = t; }
    auto xmin() const -> Type { return _xmin; }
    auto xmax() const -> Type { return _xmax; }

  private:

    Type _xmin;
    Type _xmax;

}; // class Domain
} // namespace KO_NS

#endif

// -------------------------------------------------------------------------- //