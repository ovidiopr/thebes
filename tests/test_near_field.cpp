#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <map>
#include <memory>
#include <string>

#include "thebes/solve.hpp"
#include "test_utils.hpp"

using namespace thebes;

namespace {

FixedResult solve(const ShapePtr& shape, double k, cdouble m, int nmax, int nquad, const IncidentParams& inc) {
  Options o;
  o.get_r = true;
  return solve_fixed(Params{shape, k, m, nmax, nquad}, inc, o);
}

// Random points on spheres of the given radii
void sample(const std::vector<double>& radii, int per_radius, VectorXd& x, VectorXd& y, VectorXd& z) {
  const Eigen::Index n = static_cast<Eigen::Index>(radii.size())*per_radius;
  x.resize(n);
  y.resize(n);
  z.resize(n);
  Eigen::Index i = 0;
  for (double r : radii)
    for (int j = 0; j < per_radius; ++j, ++i) {
      // golden-angle spiral directions
      const double t = std::acos(1.0 - 2.0*(j + 0.5)/per_radius), p = j*pi*(3.0 - std::sqrt(5.0));
      x(i) = r*std::sin(t)*std::cos(p);
      y(i) = r*std::sin(t)*std::sin(p);
      z(i) = r*std::cos(t);
    }
}

}  // namespace

TEST_CASE("Near field of spheres matches Mie theory", "[nearfield]") {
  const auto csv = testutil::read_csv(testutil::ref("mie_near_field.csv"));
  // rows grouped by case (the case name column is NaN); a new case starts when k changes
  std::map<double, std::vector<std::size_t>> cases;
  for (std::size_t i = 0; i < csv.rows.size(); ++i) cases[csv.rows[i][csv.col("k")]].push_back(i);
  REQUIRE(cases.size() == 2);
  for (const auto& [k, rows] : cases) {
    const auto& r0 = csv.rows[rows.front()];
    const double r = r0[csv.col("r")];
    const cdouble m(r0[csv.col("m_re")], r0[csv.col("m_im")]);
    const IncidentParams inc = make_incident(0.0, 0.0, 0.0, 25);
    const auto fr = solve(std::make_shared<Spheroid>(2.0*r, 2.0*r), k, m, 25, 60, inc);
    const Eigen::Index n = static_cast<Eigen::Index>(rows.size());
    VectorXd x(n), y(n), z(n);
    for (Eigen::Index i = 0; i < n; ++i) {
      x(i) = csv.rows[rows[i]][csv.col("x")];
      y(i) = csv.rows[rows[i]][csv.col("y")];
      z(i) = csv.rows[rows[i]][csv.col("z")];
    }
    const NearField nf = near_field(fr.coeffs, inc, k, m, std::make_shared<Spheroid>(2.0*r, 2.0*r), x, y, z);
    double emax = 0.0, err_e = 0.0, err_h = 0.0;
    for (Eigen::Index i = 0; i < n; ++i)
      for (int c = 0; c < 3; ++c) {
        const auto& row = csv.rows[rows[i]];
        const std::string xyz(1, "xyz"[c]);
        const cdouble e(row[csv.col("E" + xyz + "_re")], row[csv.col("E" + xyz + "_im")]);
        const cdouble h(row[csv.col("H" + xyz + "_re")], row[csv.col("H" + xyz + "_im")]);
        emax = std::max(emax, std::abs(e));
        err_e = std::max(err_e, std::abs(nf.E(c, i) - e));
        err_h = std::max(err_h, std::abs(nf.H(c, i) - h));
      }
    INFO("k = " << k << ", max |E| = " << emax << ", errors E " << err_e/emax << ", H " << err_h/emax);
    CHECK(err_e/emax < 1e-4);
    CHECK(err_h/emax < 1e-4);
  }
}

TEST_CASE("Near field for m = 1 is the incident wave", "[nearfield]") {
  const auto shape = std::make_shared<Spheroid>(2.0, 4.0);
  const double k = 2.0;
  const IncidentParams inc = make_incident(0.7, 1.1, 0.4, 18);
  const auto fr = solve(shape, k, 1.0, 18, 50, inc);
  VectorXd x, y, z;
  sample({0.5, 1.2, 1.9, 2.5, 6.0}, 40, x, y, z);
  const NearField nf = near_field(fr.coeffs, inc, k, 1.0, shape, x, y, z);
  const Eigen::Vector3d khat(std::sin(0.7)*std::cos(1.1), std::sin(0.7)*std::sin(1.1), std::cos(0.7));
  const Eigen::Vector3d e0 = std::cos(0.4)*Eigen::Vector3d(std::cos(0.7)*std::cos(1.1), std::cos(0.7)*std::sin(1.1), -std::sin(0.7)) +
                             std::sin(0.4)*Eigen::Vector3d(-std::sin(1.1), std::cos(1.1), 0.0);
  const Eigen::Vector3d h0 = khat.cross(e0);
  double err = 0.0;
  for (Eigen::Index i = 0; i < x.size(); ++i) {
    const cdouble ph = std::polar(1.0, k*(khat(0)*x(i) + khat(1)*y(i) + khat(2)*z(i)));
    err = std::max({err, (nf.E.col(i) - e0.cast<cdouble>()*ph).norm(), (nf.H.col(i) - h0.cast<cdouble>()*ph).norm()});
  }
  CHECK(err < 1e-6);
}

TEST_CASE("Surface integral agrees with the scattered series away from spheroids", "[nearfield]") {
  struct Case {
    double a, c, k;
    cdouble m;
    int nmax, nquad;
  };
  for (const Case& cs : {Case{1.0, 2.0, 2.0, {0.2, 3.5}, 22, 80}, Case{2.0, 1.0, 1.5, {0.2, 3.0}, 22, 80}, Case{1.0, 2.0, 1.5, {1.4, 0.05}, 16, 60}}) {
    const auto shape = std::make_shared<Spheroid>(2.0*cs.a, 2.0*cs.c);
    const IncidentParams inc = make_incident(1.2, 0.3, 0.5, cs.nmax);
    const auto fr = solve(shape, cs.k, cs.m, cs.nmax, cs.nquad, inc);
    VectorXd x, y, z;
    const double rmax = shape->r_max();
    sample({1.7*rmax, 2.5*rmax}, 60, x, y, z);
    NearFieldOptions integral, series;
    integral.r_series = 1e3;
    series.r_series = 1e-9;
    const NearField a = near_field(fr.coeffs, inc, cs.k, cs.m, shape, x, y, z, integral);
    const NearField b = near_field(fr.coeffs, inc, cs.k, cs.m, shape, x, y, z, series);
    const double scale = b.E.cwiseAbs().maxCoeff();
    INFO("a = " << cs.a << ", c = " << cs.c);
    CHECK((a.E - b.E).cwiseAbs().maxCoeff()/scale < 1e-5);
    CHECK((a.H - b.H).cwiseAbs().maxCoeff()/scale < 1e-5);
  }
}

TEST_CASE("Near field close to the particle needs the internal coefficients", "[nearfield]") {
  const auto shape = std::make_shared<Spheroid>(2.0, 4.0);
  const IncidentParams inc = make_incident(0.0, 0.0, 0.0, 10);
  const auto fr = solve_fixed(Params{shape, 1.0, cdouble(1.5, 0.0), 10, 30}, inc);
  VectorXd x(1), y(1), z(1), far(1);
  x << 0.1;
  y << 0.0;
  z << 0.0;
  CHECK_THROWS_AS(near_field(fr.coeffs, inc, 1.0, cdouble(1.5, 0.0), shape, x, y, z), std::invalid_argument);
  far << 20.0;
  CHECK_NOTHROW(near_field(fr.coeffs, inc, 1.0, cdouble(1.5, 0.0), shape, far, y, z));
}
