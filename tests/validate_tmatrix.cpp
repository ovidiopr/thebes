// Writes CSV data for the T-matrix validation figure (sphere vs Mie, SMARTIES cases, nanorod convergence)
#include <cstdio>
#include <memory>
#include <string>

#include "thebes/solve.hpp"
#include "test_utils.hpp"

using namespace thebes;

int main() {
  // sphere S3 (x = 20, m = 1.5+0.02i) against Mie coefficients
  const auto cc = testutil::read_csv(testutil::ref("mie_coefficients.csv"));
  std::vector<cdouble> an, bn;
  for (const auto& r : cc.rows)
    if (r[cc.col("r")] == 20.0 && r[cc.col("k")] == 1.0 && r[cc.col("m_re")] == 1.5) {
      an.emplace_back(r[cc.col("an_re")], r[cc.col("an_im")]);
      bn.emplace_back(r[cc.col("bn_re")], r[cc.col("bn_im")]);
    }
  std::printf("#sphere\nalgorithm,n,err_a,err_b\n");
  for (Algorithm alg : {Algorithm::Spheroid, Algorithm::Generic}) {
    Params p;
    p.shape = std::make_shared<Spheroid>(40.0, 40.0);
    p.k = 1.0;
    p.m = cdouble(1.5, 0.02);
    p.nmax = 50;
    p.nquad = 80;
    Options o;
    o.algorithm = alg;
    const auto res = solve_t(p, o);
    for (const auto& e : res.tr) {
      if (e.m != 1) continue;
      VectorXi nv;
      const MatrixXcd T = full_matrix(e.T, &nv);
      const Eigen::Index Nm = nv.size();
      for (Eigen::Index i = 0; i < Nm; ++i) {
        const int n = nv(i);
        std::printf("%s,%d,%.6e,%.6e\n", alg == Algorithm::Spheroid ? "spheroid" : "generic", n,
                    std::abs(T(Nm + i, Nm + i) + an[n - 1])/std::abs(an[n - 1]), std::abs(T(i, i) + bn[n - 1])/std::abs(bn[n - 1]));
      }
    }
  }
  // SMARTIES cases
  const auto cases = testutil::read_csv(testutil::ref("smarties_cases.csv"));
  std::printf("#cases\ncase,Cext,Csca,Cabs,NQ,NB\n");
  const char* ids[] = {"F1", "F2", "T1", "T2"};
  for (int row = 0; row < 4; ++row) {
    const auto& r = cases.rows[row];
    Params p;
    p.shape = std::make_shared<Spheroid>(2.0*r[cases.col("a")], 2.0*r[cases.col("c")]);
    p.k = r[cases.col("k1")];
    p.m = cdouble(r[cases.col("s_re")], r[cases.col("s_im")]);
    p.nmax = static_cast<int>(r[cases.col("N")]);
    p.nquad = static_cast<int>(r[cases.col("nNbTheta")]);
    Options o;
    o.delta = static_cast<int>(r[cases.col("Delta")]);
    const auto res = solve_t(p, o);
    std::printf("%s,%.17g,%.17g,%.17g,%d,%d\n", ids[row], res.oa.Cext, res.oa.Csca, res.oa.Cabs, res.nq, res.nb);
  }
  // nanorod convergence (lossless, from r_ev = 1, D/L = 0.5, cap ratio 0.6)
  std::printf("#rod\nN,recip,Cext,CabsOverCext\n");
  for (int N = 6; N <= 28; N += 2) {
    Params p;
    p.shape = std::make_shared<Nanorod>(Nanorod::from_rev(1.0, 2.0, 0.6));
    p.k = 1.2;
    p.m = cdouble(1.5, 0.0);
    p.nmax = N;
    p.nquad = 300;
    Options o;
    o.delta = N;
    const auto res = solve_t(p, o);
    double gmax = 0, gw = 0;
    for (const auto& e : res.tr) gmax = std::max(gmax, full_matrix(e.T).cwiseAbs().maxCoeff());
    for (const auto& e : res.tr) {
      const MatrixXcd T = full_matrix(e.T);
      const Eigen::Index Nm = T.rows()/2;
      const MatrixXcd A = T.topLeftCorner(Nm, Nm), B = T.bottomRightCorner(Nm, Nm);
      gw = std::max({gw, (A - A.transpose()).cwiseAbs().maxCoeff()/gmax, (B - B.transpose()).cwiseAbs().maxCoeff()/gmax});
    }
    std::printf("%d,%.6e,%.17g,%.6e\n", N, gw, res.oa.Cext, res.oa.Cabs/res.oa.Cext);
  }
  return 0;
}
