/* -----------------------------------------------------------------------------
   KO - Computer Simulation of Dynamic Phenomena

   See the README file in the top-level directory.
----------------------------------------------------------------------------- */

#ifndef MESH_H
#define MESH_H

#include "pointers.h"
#include "array.h"

namespace KO_NS {

class Mesh : protected Pointers {

  public:

    enum MESH_TYPE { EULERIAN = 0, LAGRANGIAN = 1 };

  public:

    Mesh(class KO *);

    auto init(int n) -> void;

    auto set_mesh(int narg, const std::vector<std::string> &args) -> void;

    auto type() const -> MESH_TYPE { return _type; }
    auto set_type(MESH_TYPE t) -> void { _type = t; }

    auto n_nodes() const -> int { return _x.size(1); }
    auto n_zones() const -> int { return _n_zones; }

    auto xmin() const -> double { return _xmin; }
    auto xmax() const -> double { return _xmax; }
    auto dx() const -> double { return _dx; }
    auto set_xmin(double v) -> void { _xmin = v; }
    auto set_xmax(double v) -> void { _xmax = v; }

    auto x(int i) const -> double { return _x[i]; }
    auto x(int i) -> double & { return _x[i]; }
    auto u(int i) const -> double { return _u[i]; }
    auto u(int i) -> double & { return _u[i]; }
    auto set_u(int i, double v) -> void { _u[i] = v; }

    auto vol(int i) const -> double { return _vol[i]; }
    auto rho(int i) const -> double { return _rho[i]; }
    auto rho(int i) -> double & { return _rho[i]; }
    auto p(int i) const -> double { return _p[i]; }
    auto p(int i) -> double & { return _p[i]; }
    auto srr(int i) const -> double { return _srr[i]; }
    auto srr(int i) -> double & { return _srr[i]; }
    auto stt(int i) const -> double { return _stt[i]; }
    auto stt(int i) -> double & { return _stt[i]; }
    auto e(int i) const -> double { return _e[i]; }
    auto e(int i) -> double & { return _e[i]; }

    auto c(int i) const -> double { return _c[i]; }
    auto c(int i) -> double & { return _c[i]; }

    auto a(int i) -> double & { return _a[i]; }

    auto q(int i) const -> double { return _q[i]; }
    auto q(int i) -> double & { return _q[i]; }

    auto zone_mat(int i) const -> int { return _zone_mat[i]; }
    auto set_zone_mat(int i, int v) -> void { _zone_mat[i] = v; }

    auto zone_mass(int i) const -> double { return _zone_mass[i]; }
    auto zone_mass(int i) -> double & { return _zone_mass[i]; }
    auto mass(int i) const -> double { return _mass[i]; }
    auto mass(int i) -> double & { return _mass[i]; }

    auto compute_volumes() -> void;
    auto compute_density() -> void;
    auto compute_forces() -> void;

    auto apply_boundary() -> void;

  public:

    inline double** get_x() const { return position; }

  private:

    double **position; //, **v, *f;

  private:

    MESH_TYPE _type;
    double _xmin;
    double _xmax;
    double _dx;
    int _n_zones;

    Array<double> _x;
    Array<double> _u;
    Array<double> _a;
    Array<double> _mass;

    Array<double> _vol;
    Array<double> _zone_mass;
    Array<double> _rho;
    Array<double> _p;
    Array<double> _q;
    Array<double> _srr;
    Array<double> _stt;
    Array<double> _e;
    Array<double> _c;

    Array<int> _zone_mat;

}; // class Mesh
} // namespace KO_NS

#endif

// -------------------------------------------------------------------------- //