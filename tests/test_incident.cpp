#include <catch2/catch_test_macros.hpp>
#include <cmath>

#include "named_incidence.hpp"
#include "thebes/angular.hpp"
#include "thebes/incident.hpp"
#include "test_utils.hpp"

using thebes::cdouble;

TEST_CASE("Incident coefficients match Mishchenko C.57-C.58", "[incident]") {
  const auto csv = testutil::read_csv(testutil::ref("lowlevel/incident.csv"));
  const int nmax = 25;
  double worst = 0.0;
  for (int k = 0; k < 2; ++k) {
    const auto inc = (k == 0) ? thebes::make_incident(1.2, 0.4, 0.9, nmax) : thebes_test::named_incident("KxEz", nmax);
    const auto c = thebes::incident_coefficients(nmax, inc);
    for (const auto& r : csv.rows) {
      if (std::abs(r[0] - inc.theta_inc) > 1e-15 || std::abs(r[2] - inc.alpha_pol) > 1e-15) continue;
      const int p = thebes::p_index(static_cast<int>(r[3]), static_cast<int>(r[4]));
      const double scale = std::sqrt(4.0*thebes::pi*(2.0*r[3] + 1.0));
      worst = std::max(worst, std::abs(c.binc(p) - cdouble(r[5], r[6]))/scale);
      worst = std::max(worst, std::abs(c.ainc(p) - cdouble(r[7], r[8]))/scale);
    }
  }
  INFO("worst scaled error " << worst);
  CHECK(worst < 1e-14);
}

TEST_CASE("sum_m |a_nm|^2 + |b_nm|^2 is rotation invariant", "[incident]") {
  const int nmax = 20;
  const auto ref = thebes::incident_coefficients(nmax, thebes_test::named_incident("KzEx", nmax));
  for (const auto& inc : {thebes_test::named_incident("KxEz", nmax), thebes_test::named_incident("KyEx", nmax),
                          thebes::make_incident(0.3, 2.1, -0.7, nmax), thebes::make_incident(2.9, -1.0, 1.4, nmax)}) {
    const auto c = thebes::incident_coefficients(nmax, inc);
    for (int n = 1; n <= nmax; ++n) {
      double s0 = 0.0, s1 = 0.0;
      for (int m = -n; m <= n; ++m) {
        const int p = thebes::p_index(n, m);
        s0 += std::norm(ref.ainc(p)) + std::norm(ref.binc(p));
        s1 += std::norm(c.ainc(p)) + std::norm(c.binc(p));
      }
      CHECK(std::abs(s1/s0 - 1.0) < 1e-13);
    }
  }
}

TEST_CASE("Axial incidence only couples to |m| = 1", "[incident]") {
  const int nmax = 10;
  const auto c = thebes::incident_coefficients(nmax, thebes_test::named_incident("KzEx", nmax));
  for (int n = 1; n <= nmax; ++n)
    for (int m = -n; m <= n; ++m) {
      const int p = thebes::p_index(n, m);
      if (std::abs(m) != 1) {
        CHECK(std::abs(c.ainc(p)) < 1e-15);
        CHECK(std::abs(c.binc(p)) < 1e-15);
      }
    }
  CHECK_THROWS(thebes_test::named_incident("KqEz", nmax));
}
