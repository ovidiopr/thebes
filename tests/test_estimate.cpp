#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <memory>
#include <vector>

#include "thebes/materials.hpp"
#include "thebes/solve.hpp"

using namespace thebes;

namespace {

// gold particle in water at wavelength lambda (nm)
Params gold(ShapePtr shape, double lambda) {
  Params p;
  p.shape = std::move(shape);
  p.k = 2.0*pi*1.33/lambda;
  p.m = std::sqrt(eps_au(lambda))/1.33;
  return p;
}

Options generic() {
  Options o;
  o.algorithm = Algorithm::Generic;
  return o;
}

// <Cext> from azimuthal orders 0 and 1
double cext01(Params p, int nmax, int nquad, Options o) {
  p.nmax = nmax;
  p.nquad = nquad;
  o.mvalues = {0, 1};
  return solve_t(p, o).oa.Cext;
}

}  // namespace

TEST_CASE("Wiscombe number of terms", "[estimate]") {
  REQUIRE(wiscombe_nmax(1.0) == 6);       // x + 4 x^(1/3) + 1
  REQUIRE(wiscombe_nmax(8.0) == 17);
  REQUIRE(wiscombe_nmax(27.0) == 42);     // x + 4.05 x^(1/3) + 2 = 41.15
  REQUIRE(wiscombe_nmax(8000.0) == 8082);  // x + 4 x^(1/3) + 2
}

TEST_CASE("Estimated error is not below the true error (generic algorithm on spheroids)", "[estimate]") {
  // the spheroid algorithm gives the exact <Cext>; the generic algorithm loses precision for elongated spheroids
  for (double ar : {2.0, 10.0})
    for (double lambda : {500.0, 800.0}) {
      Params p = gold(std::make_shared<Spheroid>(20.0, 20.0*ar), lambda);
      Options exact;
      exact.algorithm = Algorithm::Spheroid;
      const double truth = cext01(p, 40, 300, exact);
      int nmax = 0, nquad = 0;
      double err = 0;
      REQUIRE(estimate_nmax_nquad(p, generic(), 1e-8, nmax, nquad, &err));
      REQUIRE(nmax >= wiscombe_nmax(p.k*p.shape->r_max()));
      const double trueErr = std::abs(cext01(p, nmax, nquad, generic())/truth - 1.0);
      INFO("AR " << ar << " lambda " << lambda << ": nmax " << nmax << ", nquad " << nquad << ", estimated " << err << ", true " << trueErr);
      REQUIRE(trueErr <= std::max(1.5*err, 1e-9));
      if (ar == 2.0) REQUIRE(err < 1e-7);
    }
}

TEST_CASE("Gold nanorods with large aspect ratios get an estimate", "[estimate]") {
  // these failed before 0.3: nquad was converged at an nmax already past the precision limit
  for (double ar : {4.0, 10.0, 20.0}) {
    Params p = gold(std::make_shared<Nanorod>(20.0, 20.0*ar, 10.0), 500.0);
    int nmax = 0, nquad = 0;
    double err = 0;
    INFO("AR " << ar);
    REQUIRE(estimate_nmax_nquad(p, Options{}, 1e-8, nmax, nquad, &err));
    REQUIRE(nmax >= wiscombe_nmax(p.k*p.shape->r_max()));
    REQUIRE(err < 0.05);
  }
}

TEST_CASE("A given nmax or nquad is kept", "[estimate]") {
  Params p = gold(std::make_shared<Nanorod>(20.0, 80.0, 10.0), 700.0);
  p.nmax = 12;
  int nmax = 0, nquad = 0;
  REQUIRE(estimate_nmax_nquad(p, Options{}, 1e-8, nmax, nquad));
  REQUIRE(nmax == 12);
  REQUIRE(nquad > 0);
  p.nmax = 0;
  p.nquad = 90;
  REQUIRE(estimate_nmax_nquad(p, Options{}, 1e-8, nmax, nquad));
  REQUIRE(nquad == 90);
  // a spectrum with a given nmax and automatic nquad uses that nmax at every wavelength
  const std::vector<double> lambda = {500.0, 650.0, 800.0};
  std::vector<cdouble> n;
  for (double l : lambda) n.push_back(std::sqrt(eps_au(l)));
  const auto sp = SpectrumParams::from_index(std::make_shared<Nanorod>(20.0, 80.0, 10.0), lambda, n, 1.33, 9, 0);
  const SpectrumResult r = solve_t_spectrum(sp);
  REQUIRE(r.nmax == 9);
  REQUIRE(r.nquad > 0);
}

TEST_CASE("One nmax for a spectrum", "[estimate]") {
  std::vector<double> lambda;
  std::vector<cdouble> n;
  for (double l = 500.0; l <= 900.0; l += 50.0) {
    lambda.push_back(l);
    n.push_back(std::sqrt(eps_au(l)));
  }
  const auto sp = SpectrumParams::from_index(std::make_shared<Spheroid>(30.0, 90.0), lambda, n, 1.33, 0, 0);
  REQUIRE(estimation_wavelengths(sp).size() == 3);  // shortest, middle and longest; the largest k|m| is one of them here or a fourth
  int nmax = 0, nquad = 0;
  double err = 0;
  REQUIRE(estimate_nmax_nquad_spectrum(sp, Options{}, 1e-8, nmax, nquad, &err));
  REQUIRE(err <= 1e-8);
  // at both ends of the range the chosen nmax and nquad converge <Cext>: two orders more change it by less than 1e-8
  for (std::size_t i : {std::size_t(0), lambda.size() - 1}) {
    Params p = gold(sp.shape, lambda[i]);
    REQUIRE(nmax >= wiscombe_nmax(p.k*p.shape->r_max()));
    REQUIRE(std::abs(cext01(p, nmax + 2, nquad, Options{})/cext01(p, nmax, nquad, Options{}) - 1.0) < 1e-8);
  }
  const SpectrumResult r = solve_t_spectrum(sp);
  REQUIRE(r.nmax == nmax);
  REQUIRE(r.nquad == nquad);
  REQUIRE(r.auto_error == err);
}

TEST_CASE("The scans of a spectrum stop at the orders that can be chosen", "[estimate]") {
  // the scans advance together and stop at the last order that every usable scan has; the choice must be that of complete scans,
  // combined as estimate_nmax_nquad_spectrum does
  std::vector<double> lambda;
  std::vector<cdouble> n;
  for (double l = 400.0; l <= 900.0; l += 25.0) {
    lambda.push_back(l);
    n.push_back(std::sqrt(eps_au(l)));
  }
  // a fixed nquad keeps the complete scans cheap; the scan at the longest wavelength ends long before the others
  const auto sp = SpectrumParams::from_index(std::make_shared<Nanorod>(20.0, 60.0, 10.0), lambda, n, 1.33, 0, 36);
  int nmax = 0, nquad = 0;
  double err = 0;
  REQUIRE(estimate_nmax_nquad_spectrum(sp, Options{}, 1e-8, nmax, nquad, &err));
  // complete scans at the same wavelengths
  std::vector<NmaxScan> scans;
  for (std::size_t i : estimation_wavelengths(sp)) {
    Params p = gold(sp.shape, lambda[i]);
    p.nmax = 0;
    p.nquad = 36;
    scans.push_back(scan_nmax(p, Options{}, 1e-8, 8));
  }
  int nlo = 0, nhi = 1 << 30;
  for (const NmaxScan& s : scans) {
    nlo = std::max(nlo, s.nmax.front());
    nhi = std::min(nhi, s.nmax.back());
  }
  double best = 1e300;
  std::vector<double> worst;
  std::vector<int> quad;
  for (int k = nlo; k <= nhi; ++k) {
    double e = 0;
    int q = 0;
    for (const NmaxScan& s : scans) {
      e = std::max(e, s.err[static_cast<std::size_t>(k - s.nmax.front())]);
      q = std::max(q, s.nquad[static_cast<std::size_t>(k - s.nmax.front())]);
    }
    worst.push_back(e);
    quad.push_back(q);
    best = std::min(best, e);
  }
  REQUIRE(nhi < scans.front().nmax.back());  // the complete scans go further than the orders that can be chosen
  std::size_t i = 0;
  while (worst[i] > std::max(1e-8, 2.0*best)) ++i;
  CHECK(nmax == nlo + static_cast<int>(i));
  CHECK(nquad == quad[i]);
  CHECK(err == worst[i]);
}

TEST_CASE("Beyond double precision the estimate is refused or reports a large error", "[estimate]") {
  // generic algorithm, spheroid of aspect ratio 20 at 1500 nm: precision is lost before nmax converges; whether the estimate is
  // refused depends on round-off, so only an accepted estimate claiming an error near the requested one is wrong
  Params p = gold(std::make_shared<Spheroid>(20.0, 400.0), 1500.0);
  REQUIRE(scan_nmax(p, generic(), 1e-8).stopped_by_precision);
  int nmax = 0, nquad = 0;
  double err = 0;
  const bool ok = estimate_nmax_nquad(p, generic(), 1e-8, nmax, nquad, &err);
  INFO("accepted " << ok << " nmax " << nmax << " err " << err);
  CHECK((!ok || err > 1e-2));
}

TEST_CASE("Each segment of a rod gets at least a quarter of the points", "[estimate]") {
  const auto rod = std::make_shared<Nanorod>(20.0, 400.0, 10.0);  // cap angle 0.053 rad, 3 % of the range
  const Geometry g = make_geometry(rod, 400);
  const double corner = rod->breakpoints().at(0);
  int cap = 0;
  for (Eigen::Index i = 0; i < g.theta.size(); ++i)
    if (g.theta(i) < corner) ++cap;
  REQUIRE(cap == 100);
  REQUIRE(g.theta.size() == 400);
  // the weights still integrate d(cos theta) over (0, pi/2) exactly, doubled for the half range
  REQUIRE(std::abs(g.wTheta.sum() - 2.0) < 1e-13);
}

TEST_CASE("Empirical nmax and nquad", "[estimate]") {
  const cdouble m = std::sqrt(eps_au(700.0))/1.33;
  const double k = 2.0*pi*1.33/700.0;
  REQUIRE(empirical_nmax(Chebyshev(50.0, 0.1, 4), k, m) == -1);
  REQUIRE(empirical_nquad(Chebyshev(50.0, 0.1, 4), 10) == -1);
  REQUIRE(empirical_nmax(Nanorod(20.0, 10.0, 0.0), k, m) == -1);  // a disc: outside the fit
  for (double ar : {0.2, 1.0, 3.0, 15.0}) {
    const Spheroid s(40.0, 40.0*ar);
    const int n = empirical_nmax(s, k, m);
    INFO("AR " << ar);
    REQUIRE(n >= wiscombe_nmax(k*s.r_max()));
    REQUIRE(empirical_nquad(s, n) >= 16);
  }
  // no jump between the fits for x <= 4 and x > 4, which are blended over 3 < x < 5
  const Spheroid s(1.0, 3.0);
  for (double mm : {1.5, 3.0}) {
    int prev = empirical_nmax(s, 2.0/s.r_max(), mm);
    for (double x = 2.0; x <= 6.0; x += 0.05) {
      const int n = empirical_nmax(s, x/s.r_max(), mm);
      REQUIRE(std::abs(n - prev) <= 2);
      prev = n;
    }
  }
}

TEST_CASE("Spheroids accepted from the empirical formulas are accurate", "[estimate]") {
  // the spheroid algorithm at large nmax and nquad gives the reference
  struct Case {
    double d, l, lambda;
    cdouble m;
  };
  for (const Case& c : {Case{40.0, 120.0, 700.0, std::sqrt(eps_au(700.0))/1.33}, Case{100.0, 30.0, 500.0, cdouble(1.6, 0.01)},
                        Case{200.0, 400.0, 600.0, cdouble(2.0, 0.0)}}) {
    Params p;
    p.shape = std::make_shared<Spheroid>(c.d, c.l);
    p.k = 2.0*pi*1.33/c.lambda;
    p.m = c.m;
    const int N = empirical_nmax(*p.shape, p.k, p.m);
    const int Q = empirical_nquad(*p.shape, N);
    int nmax = 0, nquad = 0;
    double err = 0;
    REQUIRE(estimate_nmax_nquad(p, Options{}, 1e-8, nmax, nquad, &err));
    INFO(c.d << " x " << c.l << ": formula " << N << ", " << Q << "; chosen " << nmax << ", " << nquad << ", error " << err);
    REQUIRE(nmax == N);  // the check passed
    REQUIRE(nquad == Q);
    REQUIRE(err <= 1e-8);
    const double truth = cext01(p, N + 12, 3*Q, Options{});
    REQUIRE(std::abs(cext01(p, nmax, nquad, Options{})/truth - 1.0) <= 2e-8);
  }
}

TEST_CASE("The quick error estimate of given values follows the true error", "[estimate]") {
  // gold spheroids, generic algorithm, against the spheroid algorithm
  for (double ar : {2.0, 10.0}) {
    Params p = gold(std::make_shared<Spheroid>(20.0, 20.0*ar), 800.0);
    Options exact;
    exact.algorithm = Algorithm::Spheroid;
    const double truth = cext01(p, 40, 300, exact);
    for (int n : {4, 8, 12}) {
      p.nmax = n;
      p.nquad = 200;
      int w = 0;
      const double est = estimate_error(p, generic(), &w);
      const double trueErr = std::abs(cext01(p, n, 200, generic())/truth - 1.0);
      INFO("AR " << ar << " nmax " << n << ": estimated " << est << ", true " << trueErr);
      REQUIRE(w == wiscombe_nmax(p.k*p.shape->r_max()));
      // never far below the true error (it is far above it where nmax + 4 has lost precision, which errs on the safe side), and
      // close to it where truncation dominates
      REQUIRE((std::max(est, trueErr) < 1e-9 || est > 0.3*trueErr));
      if (n <= 8) REQUIRE(est < 3.0*trueErr + 1e-9);
    }
  }
  // a spectrum: the worst of the estimation wavelengths, at least each of them
  const std::vector<double> lambda = {500.0, 650.0, 800.0};
  std::vector<cdouble> n;
  for (double l : lambda) n.push_back(std::sqrt(eps_au(l)));
  const auto sp = SpectrumParams::from_index(std::make_shared<Nanorod>(20.0, 60.0, 10.0), lambda, n, 1.33, 15, 60);
  const double e = estimate_error_spectrum(sp);
  for (std::size_t i = 0; i < lambda.size(); ++i) {
    Params q;
    q.shape = sp.shape;
    q.k = sp.k[i];
    q.m = sp.m[i];
    q.nmax = 15;
    q.nquad = 60;
    REQUIRE(estimate_error(q) <= e);
  }
  Params bad;
  bad.shape = sp.shape;
  bad.k = sp.k[0];
  bad.m = sp.m[0];
  bad.nmax = 0;
  bad.nquad = 60;
  REQUIRE_THROWS_AS(estimate_error(bad), std::invalid_argument);
}
