#include <catch2/catch_test_macros.hpp>
#include <algorithm>
#include <cmath>
#include <vector>

#include "thebes/quadrature.hpp"
#include "test_utils.hpp"

TEST_CASE("Gauss-Legendre matches numpy leggauss", "[quadrature]") {
  const auto csv = testutil::read_csv(testutil::ref("lowlevel/gauss_legendre.csv"));
  for (int n : {5, 20, 50, 121, 240, 500}) {
    std::vector<double> xr, wr;
    for (const auto& r : csv.rows)
      if (static_cast<int>(r[0]) == n) { xr.push_back(r[1]); wr.push_back(r[2]); }
    REQUIRE(static_cast<int>(xr.size()) == n);
    const auto gl = thebes::gauss_legendre(n);
    // SMARTIES order is descending; numpy is ascending
    double dx = 0.0, dw = 0.0;
    for (int i = 0; i < n; ++i) {
      dx = std::max(dx, std::abs(gl.x(n - 1 - i) - xr[i]));
      dw += std::abs(gl.w(n - 1 - i) - wr[i]);
    }
    INFO("n = " << n << ", max |dx| = " << dx << ", sum |dw| = " << dw);
    CHECK(dx < 1e-14);
    CHECK(dw < 1e-12);
  }
}

TEST_CASE("Gauss-Legendre integrates polynomials of degree 2n-1", "[quadrature]") {
  for (int n : {10, 60, 240}) {
    const auto gl = thebes::gauss_legendre(n);
    const int deg = 2*n - 2;
    const double sum = (gl.w.array()*gl.x.array().pow(deg)).sum();
    CHECK(std::abs(sum - 2.0/(deg + 1)) < 1e-14);
  }
}

TEST_CASE("Theta quadrature is increasing on (0, pi)", "[quadrature]") {
  const auto q = thebes::prepare_integrals(240);
  REQUIRE(q.theta.size() == 240);
  for (int i = 1; i < 240; ++i) CHECK(q.theta(i) > q.theta(i - 1));
  CHECK(std::abs(q.wTheta.sum() - 2.0) < 1e-13);
  const auto r = thebes::prepare_integrals(11, thebes::QuadratureType::Rectangle);
  CHECK(r.theta(0) == 0.0);
  CHECK(std::abs(r.theta(10) - thebes::pi) < 1e-15);
}
