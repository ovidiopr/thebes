#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <algorithm>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "named_incidence.hpp"
#include "thebes/materials.hpp"
#include "thebes/scattering_matrix.hpp"
#include "thebes/solve.hpp"
#include "test_utils.hpp"

using namespace thebes;

namespace {

double printed(const std::string& cs, const std::string& q) {
  const auto csv = testutil::read_csv(testutil::ref("smarties_printed.csv"));
  static const char* order[][2] = {
      {"F1", "Cext"}, {"F1", "Csca"}, {"F1", "Cabs"}, {"F1", "Cextoa"}, {"F1", "Cscaoa"}, {"F1", "Cabsoa"},
      {"F2", "Cext"}, {"F2", "Csca"}, {"F2", "Cabs"}, {"F2", "Cextoa"}, {"F2", "Cscaoa"}, {"F2", "Cabsoa"},
      {"F2", "E2"}, {"F2", "E2perp"}, {"F2", "E4"},
      {"T1", "Cextoa"}, {"T1", "Cscaoa"}, {"T1", "Cabsoa"},
      {"T2", "Cextoa"}, {"T2", "Cscaoa"}, {"T2", "Cabsoa"}, {"T2", "Cext"}, {"T2", "Csca"}, {"T2", "Cabs"}};
  for (std::size_t i = 0; i < sizeof(order)/sizeof(order[0]); ++i)
    if (cs == order[i][0] && q == order[i][1]) return csv.rows[i][csv.col("matlab")];
  throw std::runtime_error("no printed value");
}

Params case_params(int row) {
  const auto csv = testutil::read_csv(testutil::ref("smarties_cases.csv"));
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

TEST_CASE("Gold dielectric function reproduces the SMARTIES parameters", "[materials]") {
  const cdouble m = n_au(650.0)/1.33;
  CHECK(std::abs(m.real() - 0.119065) < 5e-7);
  CHECK(std::abs(m.imag() - 2.67664) < 5e-6);
  CHECK(std::abs(n_au(650.0) - std::sqrt(eps_au(650.0))) < 1e-15);
  const cdouble si = eps_si(652.5);
  CHECK(std::abs(std::sqrt(si) - cdouble(3.847, 0.016)) < 1e-12);
  CHECK(std::isnan(eps_si(100.0).real()));
  CHECK(eps_ag(500.0).real() < 0.0);
}

TEST_CASE("Fixed-orientation cross-sections match SMARTIES (F1, KxEz)", "[fixed][smarties]") {
  const Params p = case_params(0);
  const auto r = solve_fixed(p, thebes_test::named_incident("KxEz", p.nmax));
  CHECK(rel(r.fixed.Cext, printed("F1", "Cext")) < 1e-12);
  CHECK(rel(r.fixed.Csca, printed("F1", "Csca")) < 1e-12);
  CHECK(rel(r.fixed.Cabs, printed("F1", "Cabs")) < 1e-12);
}

TEST_CASE("Tutorial fixed orientation with estimated delta matches SMARTIES (T2)", "[fixed][smarties]") {
  const Params p = case_params(3);
  Options o;
  o.delta = -1;
  const auto r = solve_fixed(p, thebes_test::named_incident("KxEz", p.nmax), o);
  CHECK(rel(r.fixed.Cext, printed("T2", "Cext")) < 1e-12);
  CHECK(rel(r.fixed.Csca, printed("T2", "Csca")) < 1e-12);
  CHECK(rel(r.fixed.Cabs, printed("T2", "Cabs")) < 1e-10);
}

TEST_CASE("Surface-field averages match SMARTIES (F2)", "[fields][smarties]") {
  const Params p = case_params(1);
  const auto r = solve_surface_field(p, thebes_test::named_incident("KxEz", p.nmax), 360);
  INFO("E2 " << r.field.E2 << " E2perp " << r.field.E2perp << " E4 " << r.field.E4);
  CHECK(rel(r.fixed.fixed.Cext, printed("F2", "Cext")) < 1e-12);
  CHECK(rel(r.fixed.fixed.Csca, printed("F2", "Csca")) < 1e-12);
  CHECK(rel(r.field.E2, printed("F2", "E2")) < 1e-11);
  CHECK(rel(r.field.E2perp, printed("F2", "E2perp")) < 1e-11);
  CHECK(rel(r.field.E4, printed("F2", "E4")) < 1e-11);
  CHECK(rel(r.field.area, p.shape->surface_area()) < 1e-10);
}

TEST_CASE("Sphere: fixed cross-sections equal Mie for any incidence", "[fixed][mie]") {
  const auto cs = testutil::read_csv(testutil::ref("mie_cross_sections.csv"));
  const auto& row = cs.rows[1];  // S2, x = 5
  Params p;
  p.shape = std::make_shared<Spheroid>(2.0*row[cs.col("r")], 2.0*row[cs.col("r")]);
  p.k = row[cs.col("k")];
  p.m = cdouble(row[cs.col("m_re")], row[cs.col("m_im")]);
  p.nmax = 25;
  p.nquad = 50;
  for (const auto& inc : {thebes_test::named_incident("KzEx", p.nmax), thebes_test::named_incident("KxEz", p.nmax), make_incident(0.7, 1.9, 0.3, p.nmax)}) {
    const auto r = solve_fixed(p, inc);
    CHECK(rel(r.fixed.Cext, row[cs.col("Cext")]) < 1e-11);
    CHECK(rel(r.fixed.Csca, row[cs.col("Csca")]) < 1e-11);
  }
}

TEST_CASE("Orientation-averaged scattering matrix of a sphere equals Mie", "[scatmat][mie]") {
  const auto ref = testutil::read_csv(testutil::ref("mie_scattering_matrix.csv"));
  // second case in the file: S2 (x = 5, m = 1.5+0.02i), rows 181..361
  Params p;
  p.shape = std::make_shared<Spheroid>(10.0, 10.0);
  p.k = 1.0;
  p.m = cdouble(1.5, 0.02);
  p.nmax = 25;
  p.nquad = 50;
  const auto t = solve_t(p);
  const auto sm = scattering_matrix_oa(t.tr, p.k, t.oa.Csca, 181);
  CHECK(std::abs(sm.alpha1(0) - 1.0) < 1e-12);
  double worst = 0.0, scale = 0.0;
  for (int i = 0; i < 181; ++i) {
    const auto& r = ref.rows[181 + i];
    scale = std::max(scale, std::abs(r[ref.col("F11")]));
    worst = std::max(worst, std::abs(sm.F11(i) - r[ref.col("F11")]));
    worst = std::max(worst, std::abs(sm.F12(i) - r[ref.col("F12")]));
    worst = std::max(worst, std::abs(sm.F33(i) - r[ref.col("F33")]));
    worst = std::max(worst, std::abs(sm.F34(i) - r[ref.col("F34")]));
    CHECK(std::abs(sm.F22(i) - sm.F11(i)) < 1e-9*scale);
  }
  INFO("worst |F - Mie|/max F11 = " << worst/scale);
  CHECK(worst/scale < 1e-10);
  CHECK(std::abs(sm.g - ref.rows[181][ref.col("g")]) < 1e-10);
}

TEST_CASE("Spectrum solver equals single-wavelength solves", "[spectrum]") {
  const std::vector<double> lambda = {500.0, 650.0, 800.0};
  std::vector<cdouble> n;
  for (double l : lambda) n.push_back(n_au(l));
  const SpectrumParams sp = SpectrumParams::from_index(std::make_shared<Spheroid>(30.0, 90.0), lambda, n, 1.33, 15, 40);
  const Incidence inc{pi/2, 0.0, 0.0};  // axis along the lab x axis, E along x (SMARTIES KxEz)
  const auto spec = solve_fixed_spectrum(sp, inc);
  for (std::size_t i = 0; i < lambda.size(); ++i) {
    Params p;
    p.shape = sp.shape;
    p.k = sp.k[i];
    p.m = sp.m[i];
    p.nmax = sp.nmax;
    p.nquad = sp.nquad;
    Options o;
    o.nb = spec.nb;
    const auto r = solve_fixed(p, inc, o);
    CHECK(rel(spec.fixed[i].Cext, r.fixed.Cext) < 1e-14);
    CHECK(rel(spec.oa[i].Csca, r.oa.Csca) < 1e-14);
  }
  const auto sf = solve_surface_field_spectrum(sp, inc, 100);
  REQUIRE(sf.fields.size() == lambda.size());
  CHECK(sf.fields[1].E2 > 1.0);
}

TEST_CASE("Finite cylinders agree with Mishchenko's code (pytmatrix)", "[fixed][nanorod][pytmatrix]") {
  const auto ref = testutil::read_csv(testutil::ref("pytmatrix_cylinder.csv"));
  double worst = 0.0;
  for (std::size_t i = 0; i < ref.rows.size(); i += 2) {
    const auto& h = ref.rows[i];
    const auto& v = ref.rows[i + 1];
    Params p;
    p.shape = std::make_shared<Nanorod>(Nanorod::from_rev(h[ref.col("r_ev")], 1.0/h[ref.col("DoverL")], 0.0));
    p.k = 1.0;
    p.m = cdouble(h[ref.col("m_re")], h[ref.col("m_im")]);
    p.nmax = 20;
    p.nquad = 100;
    Options o;
    o.delta = 8;
    o.algorithm = Algorithm::Generic;
    const auto rh = solve_fixed(p, thebes_test::named_incident("KxEy", p.nmax), o);
    const auto rv = solve_fixed(p, thebes_test::named_incident("KxEz", p.nmax), o);
    worst = std::max({worst, rel(rh.fixed.Cext, h[ref.col("Cext")]), rel(rv.fixed.Cext, v[ref.col("Cext")]),
                      rel(rh.fixed.Csca, h[ref.col("Csca")]), rel(rv.fixed.Csca, v[ref.col("Csca")])});
  }
  INFO("worst relative difference " << worst);
  CHECK(worst < 2e-3);
}

TEST_CASE("Chebyshev particles agree with Mishchenko's code", "[fixed][chebyshev][pytmatrix]") {
  const auto ref = testutil::read_csv(testutil::ref("pytmatrix_chebyshev.csv"));
  double worst = 0.0;
  for (std::size_t i = 0; i < ref.rows.size(); i += 2) {
    const auto& h = ref.rows[i];
    const auto& v = ref.rows[i + 1];
    Params p;
    p.shape = std::make_shared<Chebyshev>(
        Chebyshev::from_rev(h[ref.col("r_ev")], h[ref.col("eps")], static_cast<int>(h[ref.col("n")])));
    p.k = 1.0;
    p.m = cdouble(h[ref.col("m_re")], h[ref.col("m_im")]);
    p.nmax = 32;
    p.nquad = 200;
    const auto rh = solve_fixed(p, thebes_test::named_incident("KxEy", p.nmax));
    const auto rv = solve_fixed(p, thebes_test::named_incident("KxEz", p.nmax));
    worst = std::max({worst, rel(rh.fixed.Cext, h[ref.col("Cext")]), rel(rv.fixed.Cext, v[ref.col("Cext")]),
                      rel(rh.fixed.Csca, h[ref.col("Csca")]), rel(rv.fixed.Csca, v[ref.col("Csca")])});
  }
  INFO("worst relative difference " << worst);
  CHECK(worst < 5e-7);
}

TEST_CASE("Generic solver agrees with 212-bit references for rods and a spheroid", "[tmatrix][nanorod]") {
  const auto ref = testutil::read_csv(testutil::ref("highprec_generic.csv"));
  double worst = 0.0;
  for (const auto& r : ref.rows) {
    Params p;
    const double d = r[ref.col("diameter")], l = r[ref.col("length")];
    if (r[ref.col("shape")] == 0.0)
      p.shape = std::make_shared<Nanorod>(d, l, r[ref.col("cap_height")]);
    else
      p.shape = std::make_shared<Spheroid>(d, l);
    p.k = r[ref.col("k")];
    p.m = cdouble(r[ref.col("m_re")], r[ref.col("m_im")]);
    p.nmax = static_cast<int>(r[ref.col("nmax")]);
    p.nquad = static_cast<int>(r[ref.col("nquad")]);
    Options o;
    o.mvalues = {0, 1};
    o.algorithm = Algorithm::Generic;
    worst = std::max(worst, rel(solve_t(p, o).oa.Cext, r[ref.col("Cext01")]));
  }
  INFO("worst relative difference " << worst);
  CHECK(worst < 2e-8);
}

TEST_CASE("Loss of precision in the generic solver is reported", "[nanorod]") {
  Params p;
  p.shape = std::make_shared<Nanorod>(Nanorod::from_rev(1.0, 2.0, 0.0));
  p.k = 1.0;
  p.m = cdouble(1.5, 0.02);
  p.nmax = 32;
  p.nquad = 148;
  Options o;
  o.delta = 32;
  o.algorithm = Algorithm::Generic;
  std::string msg;
  o.log = [&msg](const std::string& m) { msg += m; };
  solve_t(p, o);
  CHECK(msg.find("negative absorption") != std::string::npos);
}

TEST_CASE("Orientation-averaged scattering matrix of nonspherical particles is unchanged", "[scatmat][regression]") {
  // regression values of v0.2.0 for two spheroids and a rod; F11 is normalized to <F11> = 1
  const auto ref = testutil::read_csv(testutil::ref("scatmat_regression.csv"));
  const std::vector<std::pair<std::string, ShapePtr>> cases{{"P1", std::make_shared<Spheroid>(2.0, 4.0)},
                                                            {"O1", std::make_shared<Spheroid>(90.0, 30.0)},
                                                            {"R1", std::make_shared<Nanorod>(1.2, 2.8, 0.4)}};
  for (std::size_t c = 0; c < cases.size(); ++c) {
    const auto& r0 = ref.rows[91*c];
    Params p;
    p.shape = cases[c].second;
    p.k = r0[ref.col("k")];
    p.m = cdouble(r0[ref.col("m_re")], r0[ref.col("m_im")]);
    p.nmax = static_cast<int>(r0[ref.col("nmax")]);
    p.nquad = static_cast<int>(r0[ref.col("nquad")]);
    Options o;
    if (c == 2) o.delta = 8;
    const auto t = solve_t(p, o);
    const auto sm = scattering_matrix_oa(t.tr, p.k, t.oa.Csca, 91);
    double worst = 0.0, scale = 0.0;
    for (int i = 0; i < 91; ++i) {
      const auto& r = ref.rows[91*c + i];
      scale = std::max(scale, r[ref.col("F11")]);
      const double got[] = {sm.F11(i), sm.F22(i), sm.F33(i), sm.F44(i), sm.F12(i), sm.F34(i)};
      const char* names[] = {"F11", "F22", "F33", "F44", "F12", "F34"};
      for (int k = 0; k < 6; ++k) worst = std::max(worst, std::abs(got[k] - r[ref.col(names[k])]));
    }
    INFO(cases[c].first << ": worst |F - ref|/max F11 = " << worst/scale);
    CHECK(worst/scale < 1e-12);
    CHECK(std::abs(sm.g - r0[ref.col("g")]) < 1e-12);
    // normalization: (1/2) int F11 sin(theta) dtheta = 1 is alpha1_0 = 1
    CHECK(std::abs(sm.alpha1(0) - 1.0) < 1e-12);
  }
}

TEST_CASE("Clebsch-Gordan series match exact values", "[scatmat][cg]") {
  // <a alpha b beta | J, alpha + beta> from SymPy
  const double ref[][6] = {{1, 0, 1, 0, 0, -0.57735026918962576451},   {1, 0, 1, 0, 1, 0},
                           {1, 0, 1, 0, 2, 0.81649658092772603273},    {2, 1, 3, -1, 1, -0.47809144373375745599},
                           {2, 1, 3, -1, 2, -0.37796447300922722721},  {2, 1, 3, -1, 5, 0.48795003647426658968},
                           {5, -2, 7, 3, 2, -0.39980014987510927665},  {5, -2, 7, 3, 3, 0.059131239598908261882},
                           {5, -2, 7, 3, 12, 0.21936778185928404699},  {12, 0, 12, 0, 0, 0.2},
                           {12, 0, 12, 0, 12, 0.24235419686623423403}, {12, 0, 12, 0, 24, 0.47619301215585441163},
                           {20, 7, 15, -5, 5, 0.28352428860989095814}, {20, 7, 15, -5, 6, 0},
                           {20, 7, 15, -5, 35, 0.060060086758976001427}, {30, 1, 25, 2, 5, -0.087524447565485521088},
                           {30, 1, 25, 2, 30, -0.16433638971689363782}, {30, 1, 25, 2, 55, 0.38419979083604663915},
                           {40, -1, 40, 2, 1, -0.13599976087975152575}, {40, -1, 40, 2, 2, 0.011266572347371358009},
                           {40, -1, 40, 2, 40, -0.13479893995752940755}, {40, -1, 40, 2, 80, 0.33521118183313213164}};
  for (const auto& r : ref) {
    int Jmin = 0;
    const auto c = clebsch_gordan(int(r[0]), int(r[1]), int(r[2]), int(r[3]), Jmin);
    INFO(r[0] << " " << r[1] << " " << r[2] << " " << r[3] << " J = " << r[4]);
    CHECK(std::abs(c[int(r[4]) - Jmin] - r[5]) < 1e-14);
  }
}

TEST_CASE("Surface average of |E| equals a direct average over theta and phi", "[fields]") {
  Params p;
  p.shape = std::make_shared<Spheroid>(30.0, 90.0);
  p.k = 2.0*pi*1.33/650.0;
  p.m = n_au(650.0)/1.33;
  p.nmax = 15;
  p.nquad = 45;
  const auto r = solve_surface_field(p, thebes_test::named_incident("KxEz", p.nmax), 120);
  const Geometry g = mirror_to_full_range(make_geometry(p.shape, 120));
  double num = 0.0, den = 0.0;
  for (int k = 0; k < 2000; ++k) {
    const MatrixXcd e = field_for_phi(r.field.E, 2.0*pi*k/2000.0);
    for (Eigen::Index t = 0; t < g.theta.size(); ++t) {
      const double dS = g.r(t)*std::hypot(g.r(t), g.drdt(t))*g.wTheta(t);
      num += std::sqrt(e.col(t).squaredNorm())*dS;
      den += dS;
    }
  }
  CHECK(std::abs(r.field.Eabs/(num/den) - 1.0) < 1e-12);
  CHECK(r.field.Eabs*r.field.Eabs <= r.field.E2);
}
