#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>
#include <memory>
#include <vector>

#include "named_incidence.hpp"
#include "thebes/materials.hpp"
#include "thebes/solve.hpp"

using namespace thebes;

namespace {

std::vector<double> range(double a, double step, double b) {
  std::vector<double> v;
  for (double x = a; x <= b + 1e-9; x += step) v.push_back(x);
  return v;
}

std::vector<cdouble> au(const std::vector<double>& l) {
  std::vector<cdouble> e;
  for (double x : l) e.push_back(n_au(x));
  return e;
}

double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

void write_xs(FILE* f, const char* tag, const SpectrumResult& r) {
  for (std::size_t i = 0; i < r.lambda.size(); ++i) {
    const bool fx = !r.fixed.empty();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    std::fprintf(f, "%s,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n", tag, r.lambda[i], fx ? r.fixed[i].Cext : nan, fx ? r.fixed[i].Csca : nan,
                 fx ? r.fixed[i].Cabs : nan, r.oa[i].Cext, r.oa[i].Csca, r.oa[i].Cabs);
  }
}

}  // namespace

// Reproduces the SMARTIES spectrum example scripts and adds a gold nanorod; writes spectra_dump.csv, spectra_fields.csv, spectra_conv.csv
int main() {
  const double n_host = 1.33;
  FILE* f = std::fopen("spectra_dump.csv", "w");
  FILE* g = std::fopen("spectra_conv.csv", "w");
  std::fprintf(f, "case,lambda,Cext,Csca,Cabs,Cextoa,Cscaoa,Cabsoa\n");
  std::fprintf(g, "case,lambda,quantity,relerr,seconds\n");
  // Axis along the lab x axis and E along x: SMARTIES KxEz
  const Incidence inc15{pi/2, 0.0, 0.0}, inc20{pi/2, 0.0, 0.0};

  // ScriptSolveForFixedSpectrum: Au spheroid 30 x 90 nm in water
  {
    const auto l = range(400, 5, 1100);
    const auto sp = SpectrumParams::from_index(std::make_shared<Spheroid>(30.0, 90.0), l, au(l), n_host, 15, 45);
    double t0 = now();
    const auto r = solve_fixed_spectrum(sp, inc15);
    const double dt = now() - t0;
    write_xs(f, "spheroid_fixed", r);
    std::size_t iw = 0;
    for (std::size_t i = 0; i < l.size(); ++i)
      if (std::abs(sp.k[i]*sp.m[i]) > std::abs(sp.k[iw]*sp.m[iw])) iw = i;
    Params p{sp.shape, sp.k[iw], sp.m[iw], 20, 50};
    const auto c = solve_fixed(p, inc20);
    std::fprintf(g, "fixed,%g,Cext,%.3g,%.3f\n", l[iw], std::abs(r.fixed[iw].Cext/c.fixed.Cext - 1), dt);
    std::fprintf(g, "fixed,%g,Csca,%.3g,%.3f\n", l[iw], std::abs(r.fixed[iw].Csca/c.fixed.Csca - 1), dt);
    std::fprintf(g, "fixed,%g,Cabs,%.3g,%.3f\n", l[iw], std::abs(r.fixed[iw].Cabs/c.fixed.Cabs - 1), dt);
    std::fprintf(g, "fixed,%g,Cextoa,%.3g,%.3f\n", l[iw], std::abs(r.oa[iw].Cext/c.oa.Cext - 1), dt);
  }
  // ScriptSolveForTSpectrum with the Au sphere r = 20 nm (Mie check) and the spheroid
  {
    const auto l = range(400, 5, 900);
    const auto sp = SpectrumParams::from_index(std::make_shared<Spheroid>(40.0, 40.0), l, au(l), n_host, 15, 40);
    write_xs(f, "sphere_oa", solve_t_spectrum(sp));
  }
  // ScriptSolveForSurfaceFieldSpectrum
  {
    const auto l = range(400, 5, 900);
    const auto sp = SpectrumParams::from_index(std::make_shared<Spheroid>(30.0, 90.0), l, au(l), n_host, 15, 40);
    double t0 = now();
    const auto r = solve_surface_field_spectrum(sp, inc15, 360);
    const double dt = now() - t0;
    FILE* h = std::fopen("spectra_fields.csv", "w");
    std::fprintf(h, "case,lambda,E2,E2perp,E2par,E4\n");
    for (std::size_t i = 0; i < l.size(); ++i)
      std::fprintf(h, "spheroid,%.17g,%.17g,%.17g,%.17g,%.17g\n", l[i], r.fields[i].E2, r.fields[i].E2perp, r.fields[i].E2par,
                   r.fields[i].E4);
    std::size_t iw = 0;
    for (std::size_t i = 0; i < l.size(); ++i)
      if (std::abs(sp.k[i]*sp.m[i]) > std::abs(sp.k[iw]*sp.m[iw])) iw = i;
    Params p{sp.shape, sp.k[iw], sp.m[iw], 20, 45};
    const auto c = solve_surface_field(p, inc20, 365);
    std::fprintf(g, "surface,%g,E2,%.3g,%.3f\n", l[iw], std::abs(r.fields[iw].E2/c.field.E2 - 1), dt);
    std::fprintf(g, "surface,%g,E4,%.3g,%.3f\n", l[iw], std::abs(r.fields[iw].E4/c.field.E4 - 1), dt);
    // gold nanorod with hemispherical caps, 30 x 90 nm overall, generic EBCM
    const auto rod = std::make_shared<Nanorod>(30.0, 90.0, 15.0);
    auto spr = SpectrumParams::from_index(rod, l, au(l), n_host, 15, 80);
    Options o;
    o.delta = 8;
    o.algorithm = Algorithm::Generic;
    t0 = now();
    const auto rr = solve_surface_field_spectrum(spr, inc15, 360, o);
    const double dtr = now() - t0;
    write_xs(f, "nanorod_fixed", rr);
    for (std::size_t i = 0; i < l.size(); ++i)
      std::fprintf(h, "nanorod,%.17g,%.17g,%.17g,%.17g,%.17g\n", l[i], rr.fields[i].E2, rr.fields[i].E2perp, rr.fields[i].E2par,
                   rr.fields[i].E4);
    std::fclose(h);
    Params pr{rod, spr.k[iw], spr.m[iw], 20, 100};
    const auto cr = solve_fixed(pr, inc20, o);
    std::fprintf(g, "nanorod,%g,Cext,%.3g,%.3f\n", l[iw], std::abs(rr.fixed[iw].Cext/cr.fixed.Cext - 1), dtr);
    std::fprintf(g, "nanorod,%g,Cextoa,%.3g,%.3f\n", l[iw], std::abs(rr.oa[iw].Cext/cr.oa.Cext - 1), dtr);
  }
  std::fclose(f);
  std::fclose(g);
  return 0;
}
