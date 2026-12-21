#include <cstdio>
#include <cstdlib>
#include <memory>

#include "named_incidence.hpp"
#include "thebes/solve.hpp"
#include "test_utils.hpp"

using namespace thebes;

// Fixed-orientation broadside cross-sections of finite cylinders (nanorods with flat ends) versus N, for comparison with pytmatrix
int scan(double rev, double ar, cdouble s) {
  std::printf("nmax,delta,Cext_v,Cabs_oa_rel\n");
  for (int N = 16; N <= 36; N += 2)
    for (int D : {0, 4, 8, 16, N}) {
      Params p;
      p.shape = std::make_shared<Nanorod>(Nanorod::from_rev(rev, 1.0/ar, 0.0));
      p.k = 1.0;
      p.m = s;
      p.nmax = N;
      p.nquad = 4*N + 20;
      Options o;
      o.delta = D;
      o.algorithm = Algorithm::Generic;
      const auto v = solve_fixed(p, thebes_test::named_incident("KxEz", N), o);
      std::printf("%d,%d,%.15g,%.3g\n", N, D, v.fixed.Cext, v.oa.Cabs/v.oa.Cext);
      std::fflush(stdout);
    }
  return 0;
}

int main(int argc, char** argv) {
  if (argc > 4) return scan(std::atof(argv[1]), std::atof(argv[2]), cdouble(std::atof(argv[3]), std::atof(argv[4])));
  const auto ref = testutil::read_csv(testutil::ref("pytmatrix_cylinder.csv"));
  FILE* f = std::fopen("cylinder_compare.csv", "w");
  std::fprintf(f, "r_ev,DoverL,s_re,s_im,N,Cext_h,Csca_h,Cext_v,Csca_v,Cabs_oa_rel\n");
  for (std::size_t i = 0; i < ref.rows.size(); i += 2) {
    const auto& r = ref.rows[i];
    const double rev = r[ref.col("r_ev")], ar = r[ref.col("DoverL")];
    const cdouble s(r[ref.col("m_re")], r[ref.col("m_im")]);
    for (int N = 8; N <= 40; N += 4) {
      Params p;
      p.shape = std::make_shared<Nanorod>(Nanorod::from_rev(rev, 1.0/ar, 0.0));
      p.k = 1.0;
      p.m = s;
      p.nmax = N;
      p.nquad = 4*N + 20;
      Options o;
      o.delta = N;
      o.algorithm = Algorithm::Generic;
      try {
        const auto h = solve_fixed(p, thebes_test::named_incident("KxEy", N), o);
        const auto v = solve_fixed(p, thebes_test::named_incident("KxEz", N), o);
        std::fprintf(f, "%g,%g,%g,%g,%d,%.17g,%.17g,%.17g,%.17g,%.3g\n", rev, ar, s.real(), s.imag(), N, h.fixed.Cext, h.fixed.Csca,
                     v.fixed.Cext, v.fixed.Csca, h.oa.Cabs/h.oa.Cext);
      } catch (const std::exception& e) {
        std::fprintf(f, "%g,%g,%g,%g,%d,nan,nan,nan,nan,nan\n", rev, ar, s.real(), s.imag(), N);
      }
      std::fflush(f);
    }
  }
  std::fclose(f);
  return 0;
}
