#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <map>
#include <memory>
#include <string>

#include "thebes/materials.hpp"
#include "thebes/solve.hpp"
#include "test_utils.hpp"

using namespace thebes;

namespace {

struct MieCase {
  double r, k;
  cdouble m;
  std::vector<cdouble> an, bn;
  double Cext, Csca;
};

std::map<std::string, MieCase> load_mie() {
  std::map<std::string, MieCase> out;
  const auto cs = testutil::read_csv(testutil::ref("mie_cross_sections.csv"));
  const auto cc = testutil::read_csv(testutil::ref("mie_coefficients.csv"));
  // the case name column is text; rows are in the same order in both files
  std::vector<std::string> names = {"S1", "S2", "S3", "S4"};
  for (std::size_t i = 0; i < cs.rows.size(); ++i) {
    MieCase mc;
    mc.r = cs.rows[i][cs.col("r")];
    mc.k = cs.rows[i][cs.col("k")];
    mc.m = cdouble(cs.rows[i][cs.col("m_re")], cs.rows[i][cs.col("m_im")]);
    mc.Cext = cs.rows[i][cs.col("Cext")];
    mc.Csca = cs.rows[i][cs.col("Csca")];
    for (const auto& r : cc.rows) {
      if (r[cc.col("r")] != mc.r || r[cc.col("k")] != mc.k || r[cc.col("m_re")] != mc.m.real()) continue;
      mc.an.emplace_back(r[cc.col("an_re")], r[cc.col("an_im")]);
      mc.bn.emplace_back(r[cc.col("bn_re")], r[cc.col("bn_im")]);
    }
    out[names[i]] = mc;
  }
  return out;
}

double printed(const std::string& cs, const std::string& q) {
  const auto csv = testutil::read_csv(testutil::ref("smarties_printed.csv"));
  // columns: case, script, quantity are text; match by row order of the known layout
  static const char* order[][2] = {
      {"F1", "Cext"}, {"F1", "Csca"}, {"F1", "Cabs"}, {"F1", "Cextoa"}, {"F1", "Cscaoa"}, {"F1", "Cabsoa"},
      {"F2", "Cext"}, {"F2", "Csca"}, {"F2", "Cabs"}, {"F2", "Cextoa"}, {"F2", "Cscaoa"}, {"F2", "Cabsoa"},
      {"F2", "E2"}, {"F2", "E2perp"}, {"F2", "E4"},
      {"T1", "Cextoa"}, {"T1", "Cscaoa"}, {"T1", "Cabsoa"},
      {"T2", "Cextoa"}, {"T2", "Cscaoa"}, {"T2", "Cabsoa"}, {"T2", "Cext"}, {"T2", "Csca"}, {"T2", "Cabs"}};
  for (std::size_t i = 0; i < sizeof(order)/sizeof(order[0]); ++i)
    if (cs == order[i][0] && q == order[i][1]) return csv.rows[i][csv.col("matlab")];
  throw std::runtime_error("no printed value " + cs + " " + q);
}

Params case_params(const std::string& id) {
  const auto csv = testutil::read_csv(testutil::ref("smarties_cases.csv"));
  const int row = id == "F1" ? 0 : id == "F2" ? 1 : id == "T1" ? 2 : 3;
  const auto& r = csv.rows[row];
  Params p;
  p.shape = std::make_shared<Spheroid>(2.0*r[csv.col("a")], 2.0*r[csv.col("c")]);
  p.k = r[csv.col("k1")];
  p.m = cdouble(r[csv.col("s_re")], r[csv.col("s_im")]);
  p.nmax = static_cast<int>(r[csv.col("N")]);
  p.nquad = static_cast<int>(r[csv.col("nNbTheta")]);
  return p;
}

double rel(double a, double b) { return std::abs(a/b - 1.0); }

}  // namespace

TEST_CASE("Sphere T-matrix equals Mie coefficients (spheroid and generic paths)", "[tmatrix][mie]") {
  const auto mie = load_mie();
  for (const auto& [name, mc] : mie) {
    for (Algorithm alg : {Algorithm::Spheroid, Algorithm::Generic}) {
      Params p;
      p.shape = std::make_shared<Spheroid>(2.0*mc.r, 2.0*mc.r);
      p.k = mc.k;
      p.m = mc.m;
      p.nmax = std::max(10, static_cast<int>(mc.k*mc.r*std::abs(mc.m)) + 20);
      p.nquad = p.nmax + 20;
      Options o;
      o.algorithm = alg;
      const auto res = solve_t(p, o);
      double worst = 0.0;
      for (const auto& e : res.tr) {
        if (e.m != 1) continue;
        VectorXi nvec;
        const MatrixXcd T = full_matrix(e.T, &nvec);
        const Eigen::Index Nm = nvec.size();
        for (Eigen::Index i = 0; i < Nm; ++i) {
          const int n = nvec(i);
          const cdouble bn = mc.bn[n - 1], an = mc.an[n - 1];
          if (std::abs(an) > 1e-14) worst = std::max(worst, std::abs(T(Nm + i, Nm + i) + an)/std::abs(an));
          if (std::abs(bn) > 1e-14) worst = std::max(worst, std::abs(T(i, i) + bn)/std::abs(bn));
        }
      }
      INFO(name << (alg == Algorithm::Spheroid ? " spheroid" : " generic") << " worst coefficient error " << worst
                << " Cext " << res.oa.Cext << " vs " << mc.Cext);
      CHECK(worst < 1e-10);
      CHECK(rel(res.oa.Cext, mc.Cext) < 1e-10);
      CHECK(rel(res.oa.Csca, mc.Csca) < 1e-10);
    }
  }
}

TEST_CASE("Orientation-averaged cross-sections match SMARTIES printed output", "[tmatrix][smarties]") {
  for (const std::string id : {"T1", "F1", "F2"}) {
    const Params p = case_params(id);
    const auto res = solve_t(p);
    INFO(id << " nb=" << res.nb << " Cext=" << res.oa.Cext);
    CHECK(rel(res.oa.Cext, printed(id, "Cextoa")) < 1e-12);
    CHECK(rel(res.oa.Csca, printed(id, "Cscaoa")) < 1e-12);
    CHECK(rel(res.oa.Cabs, printed(id, "Cabsoa")) < 1e-11);
  }
}

TEST_CASE("nb estimates match SMARTIES", "[tmatrix][smarties][estimates]") {
  CHECK(solve_t(case_params("T1")).nb == 30);
  CHECK(solve_t(case_params("F1")).nb == 41);
  CHECK(solve_t(case_params("F2")).nb == 41);
}

TEST_CASE("delta estimate and nmax = 50 tutorial case match SMARTIES", "[tmatrix][smarties][estimates]") {
  Params p = case_params("T2");
  Options o;
  o.delta = -1;
  const auto res = solve_t(p, o);
  // the estimate stops on a round-off-level criterion, so it may differ from SMARTIES by one step of 2
  CHECK(std::abs(res.nq - 83) <= 2);
  CHECK(res.nb == res.nq);
  CHECK(rel(res.oa.Cext, printed("T2", "Cextoa")) < 1e-12);
  CHECK(rel(res.oa.Csca, printed("T2", "Cscaoa")) < 1e-12);
  CHECK(rel(res.oa.Cabs, printed("T2", "Cabsoa")) < 1e-10);
}

TEST_CASE("Generic and spheroid algorithms agree for a moderate spheroid", "[tmatrix][generic]") {
  Params p;
  p.shape = std::make_shared<Spheroid>(2.0, 4.0);
  p.k = 1.5;
  p.m = cdouble(1.5, 0.05);
  p.nmax = 20;
  p.nquad = 80;
  Options gen;
  gen.algorithm = Algorithm::Generic;
  const auto a = solve_t(p);
  const auto b = solve_t(p, gen);
  CHECK(rel(a.oa.Cext, b.oa.Cext) < 1e-11);
  CHECK(rel(a.oa.Csca, b.oa.Csca) < 1e-11);
}

TEST_CASE("Nanorod limit of a sphere reproduces Mie", "[tmatrix][nanorod]") {
  // no cylinder and spherical caps: the rod is a sphere of radius 5
  const auto mie = load_mie();
  const auto& mc = mie.at("S2");
  Params p;
  p.shape = std::make_shared<Nanorod>(10.0, 10.0, 5.0);
  p.k = mc.k;
  p.m = mc.m;
  p.nmax = 30;
  p.nquad = 60;
  const auto res = solve_t(p);
  CHECK(rel(res.oa.Cext, mc.Cext) < 1e-10);
  CHECK(rel(res.oa.Csca, mc.Csca) < 1e-10);
}

TEST_CASE("Lossless nanorod conserves energy and has a reciprocal T-matrix", "[tmatrix][nanorod]") {
  // edged shapes converge slowly in EBCM: N = Delta = 20 gives reciprocity ~2e-7 and energy balance ~1e-13
  Params p;
  p.shape = std::make_shared<Nanorod>(Nanorod::from_rev(1.0, 2.0, 0.6));
  p.k = 1.2;
  p.m = cdouble(1.5, 0.0);
  p.nmax = 20;
  p.nquad = 200;
  Options o;
  o.delta = 20;
  const auto res = solve_t(p, o);
  INFO("Cext " << res.oa.Cext << " Csca " << res.oa.Csca);
  CHECK(std::abs(res.oa.Cabs)/res.oa.Cext < 1e-11);
  double gmax = 0.0, worst = 0.0;
  for (const auto& e : res.tr) gmax = std::max(gmax, full_matrix(e.T).cwiseAbs().maxCoeff());
  for (const auto& e : res.tr) {
    const MatrixXcd T = full_matrix(e.T);
    const Eigen::Index Nm = T.rows()/2;
    const MatrixXcd T11 = T.topLeftCorner(Nm, Nm), T22 = T.bottomRightCorner(Nm, Nm);
    worst = std::max(worst, (T11 - T11.transpose()).cwiseAbs().maxCoeff()/gmax);
    worst = std::max(worst, (T22 - T22.transpose()).cwiseAbs().maxCoeff()/gmax);
  }
  INFO("worst reciprocity error relative to max |T| " << worst);
  CHECK(worst < 1e-6);
}

TEST_CASE("Spheroid T-matrix is reciprocal to round-off with delta > 0", "[tmatrix]") {
  Params p;
  p.shape = std::make_shared<Spheroid>(1.6, 3.2);
  p.k = 1.2;
  p.m = cdouble(1.5, 0.0);
  p.nmax = 16;
  p.nquad = 100;
  Options o;
  o.delta = 8;
  const auto res = solve_t(p, o);
  for (const auto& e : res.tr) {
    const MatrixXcd T = full_matrix(e.T);
    const Eigen::Index Nm = T.rows()/2;
    const MatrixXcd T11 = T.topLeftCorner(Nm, Nm);
    CHECK((T11 - T11.transpose()).cwiseAbs().maxCoeff() <= 1e-13*T11.cwiseAbs().maxCoeff());
  }
}

TEST_CASE("Spectrum chooses N and nquad automatically when they are 0") {
  const ShapePtr shape = std::make_shared<Spheroid>(30.0, 90.0);
  const std::vector<double> lambda{500.0, 650.0};
  const std::vector<cdouble> n{n_au(500.0), n_au(650.0)};
  const double n_host = 1.33;
  const SpectrumResult a = solve_t_spectrum(SpectrumParams::from_index(shape, lambda, n, n_host, 0, 0));
  REQUIRE(a.nmax > 0);
  REQUIRE(a.nquad > 0);
  // Same values given explicitly give the same result, and more multipoles change it by less than the target accuracy
  const SpectrumResult b = solve_t_spectrum(SpectrumParams::from_index(shape, lambda, n, n_host, a.nmax, a.nquad));
  const SpectrumResult c = solve_t_spectrum(SpectrumParams::from_index(shape, lambda, n, n_host, a.nmax + 10, a.nquad + 40));
  for (std::size_t i = 0; i < lambda.size(); ++i) {
    CHECK(a.oa[i].Cext == b.oa[i].Cext);
    CHECK(std::abs(a.oa[i].Cext/c.oa[i].Cext - 1.0) < 1e-6);
  }
}
