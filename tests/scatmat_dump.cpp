#include <cstdio>
#include <memory>

#include "thebes/scattering_matrix.hpp"
#include "thebes/solve.hpp"

using namespace thebes;

// Dumps the orientation-averaged scattering matrix of a sphere (x = 5, m = 1.5+0.02i) to scatmat_dump.csv
int main() {
  Params p;
  p.shape = std::make_shared<Spheroid>(10.0, 10.0);
  p.k = 1.0;
  p.m = cdouble(1.5, 0.02);
  p.nmax = 25;
  p.nquad = 50;
  const auto t = solve_t(p);
  const auto sm = scattering_matrix_oa(t.tr, p.k, t.oa.Csca, 181);
  FILE* f = std::fopen("scatmat_dump.csv", "w");
  std::fprintf(f, "theta_deg,F11,F22,F33,F44,F12,F34\n");
  for (int i = 0; i < 181; ++i)
    std::fprintf(f, "%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n", sm.theta_deg(i), sm.F11(i), sm.F22(i), sm.F33(i), sm.F44(i), sm.F12(i), sm.F34(i));
  std::fprintf(f, "\nl,alpha1,alpha2,alpha3,alpha4,beta1,beta2\n");
  for (int l = 0; l < sm.alpha1.size(); ++l)
    std::fprintf(f, "%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n", l, sm.alpha1(l), sm.alpha2(l), sm.alpha3(l), sm.alpha4(l), sm.beta1(l), sm.beta2(l));
  std::fprintf(f, "\nCsca,%.17g\ng,%.17g\nlmax,%d\n", t.oa.Csca, sm.g, sm.lmax);
  std::fclose(f);
  return 0;
}
