#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <map>

#include "thebes/special.hpp"
#include "test_utils.hpp"

using thebes::cdouble;

TEST_CASE("Riccati-Bessel psi and zeta match 120-digit references", "[special]") {
  const auto csv = testutil::read_csv(testutil::ref("lowlevel/riccati_bessel.csv"));
  const int czr = csv.col("z_re"), czi = csv.col("z_im"), cn = csv.col("n"), cnmax = csv.col("nmax");
  const int cpr = csv.col("psi_re"), cpi = csv.col("psi_im"), cxr = csv.col("zeta_re"), cxi = csv.col("zeta_im");
  std::map<std::pair<double, double>, thebes::special::RiccatiBessel<double>> cache;
  double worst_psi = 0.0, worst_zeta = 0.0;
  for (const auto& r : csv.rows) {
    const cdouble z(r[czr], r[czi]);
    auto key = std::make_pair(r[czr], r[czi]);
    if (!cache.count(key)) cache[key] = thebes::special::riccati_bessel<double>(z, static_cast<int>(r[cnmax]));
    const auto& rb = cache[key];
    const int n = static_cast<int>(r[cn]);
    const cdouble psi(r[cpr], r[cpi]), zeta(r[cxr], r[cxi]);
    // for real z, |zeta| is the envelope of psi and keeps zeros of psi from inflating the error
    const double env = (z.imag() == 0.0) ? std::abs(zeta) : std::abs(psi);
    worst_psi = std::max(worst_psi, std::abs(rb.psi[n] - psi)/env);
    worst_zeta = std::max(worst_zeta, std::abs(rb.zeta[n] - zeta)/std::abs(zeta));
  }
  INFO("worst psi error " << worst_psi << ", worst zeta error " << worst_zeta);
  CHECK(worst_psi < 2e-13);
  CHECK(worst_zeta < 2e-13);
}

TEST_CASE("Small arguments keep full precision (scattnlay fix)", "[special]") {
  // psi_40(0.001) and zeta_40(0.001) against the 120-digit reference
  const auto csv = testutil::read_csv(testutil::ref("lowlevel/riccati_bessel.csv"));
  const auto rb = thebes::special::riccati_bessel<double>(cdouble(0.001, 0.0), 40);
  for (const auto& r : csv.rows) {
    if (r[0] != 0.001 || r[1] != 0.0) continue;
    const int n = static_cast<int>(r[3]);
    CHECK(std::abs(rb.psi[n].real()/r[4] - 1.0) < 1e-14);
    CHECK(std::abs(rb.zeta[n].imag()/r[7] - 1.0) < 1e-14);
  }
}

TEST_CASE("Nearly real arguments keep the imaginary part (scattnlay fix)", "[special]") {
  const cdouble z(1.0, 1e-10);
  const cdouble c = thebes::special::complex_cot(z);
  const cdouble s = thebes::special::complex_sin(z);
  // Reference values from mpmath at 50 digits
  CHECK(std::abs(c.imag()/-1.4122829274373919e-10 - 1.0) < 1e-12);
  CHECK(std::abs(s.imag()/5.4030230586813972e-11 - 1.0) < 1e-12);
}

TEST_CASE("chi follows the SMARTIES sign convention x y_n(x)", "[special]") {
  thebes::ArrayXd x(2);
  x << 1.0, 7.5;
  const auto chi = thebes::rb_chi(x, 2);
  for (int i = 0; i < 2; ++i) {
    const double xx = x(i);
    CHECK(std::abs(chi(i, 0) + std::cos(xx)) < 1e-15);
    CHECK(std::abs(chi(i, 1) - (-std::cos(xx)/xx - std::sin(xx))) < 1e-15);
  }
}

TEST_CASE("Riccati-Bessel at zeros of psi_0 (z = k pi) match closed forms", "[special]") {
  const double pi = 3.14159265358979323846;
  for (double k : {1.0, 4.0, 16.0, 32.0}) {
    const double x = k*pi, s = std::sin(x), c = std::cos(x);
    const cdouble psi[4] = {s, s/x - c, (3.0/(x*x) - 1.0)*s - 3.0*c/x,
                            (15.0/(x*x*x) - 6.0/x)*s - (15.0/(x*x) - 1.0)*c};
    const double zy[4] = {-c, -c/x - s, (1.0 - 3.0/(x*x))*c - 3.0*s/x,
                          (6.0/x - 15.0/(x*x*x))*c - (15.0/(x*x) - 1.0)*s};
    const auto rb = thebes::special::riccati_bessel<double>(cdouble(x, 0.0), static_cast<int>(x) + 20);
    for (int n = 1; n <= 3; ++n) {
      INFO("z = " << x << ", n = " << n);
      CHECK(std::abs(rb.psi[n] - psi[n]) < 1e-12*std::abs(psi[n]));
      const cdouble zeta = psi[n] + cdouble(0.0, zy[n]);
      CHECK(std::abs(rb.zeta[n] - zeta) < 1e-12*std::abs(zeta));
    }
  }
}
