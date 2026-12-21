#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <complex>
#include <memory>
#include <stdexcept>

#include "named_incidence.hpp"
#include "thebes/materials.hpp"
#include "thebes/orientation.hpp"
#include "thebes/solve.hpp"

using namespace thebes;

namespace {

double rel(double a, double b) { return std::abs(a/b - 1.0); }

Params au_particle(ShapePtr shape, double lambda, int nmax, int nquad) {
  Params p;
  p.shape = std::move(shape);
  p.k = 2.0*pi*1.33/lambda;
  p.m = std::sqrt(eps_au(lambda))/1.33;
  p.nmax = nmax;
  p.nquad = nquad;
  return p;
}

CrossSections predefined(const Params& p, const SolveTResult& t, const char* type) {
  return fixed_cross_sections(p.k, field_coefficients(p.nmax, t.tr, thebes_test::named_incident(type, p.nmax)));
}

void require_close(const CrossSections& a, const CrossSections& b, double tol) {
  REQUIRE(rel(a.Cext, b.Cext) < tol);
  REQUIRE(rel(a.Csca, b.Csca) < tol);
  REQUIRE(rel(a.Cabs, b.Cabs) < tol);
}

}  // namespace

TEST_CASE("Aligned particles reproduce the predefined incidences", "[oriented]") {
  const Params p = au_particle(std::make_shared<Spheroid>(30.0, 90.0), 650.0, 10, 40);
  const SolveTResult t = solve_t(p);
  const Stokes x{1.0, 1.0, 0.0, 0.0}, y{1.0, -1.0, 0.0, 0.0};
  Orientation side;
  side.beta = pi/2;
  side.alpha = 0.0;
  // Axis along x, beam along z: E along the axis (KxEz) or across it (KxEy)
  require_close(oriented_cross_sections(p.k, p.nmax, t.tr, side, x).c, predefined(p, t, "KxEz"), 1e-12);
  require_close(oriented_cross_sections(p.k, p.nmax, t.tr, side, y).c, predefined(p, t, "KxEy"), 1e-12);
  Orientation along;
  along.beta = 0.0;
  along.alpha = 0.3;
  require_close(oriented_cross_sections(p.k, p.nmax, t.tr, along, x).c, predefined(p, t, "KzEx"), 1e-12);
}

TEST_CASE("Polarization dependence follows the Stokes vector", "[oriented]") {
  const Params p = au_particle(std::make_shared<Spheroid>(30.0, 90.0), 700.0, 10, 40);
  const SolveTResult t = solve_t(p);
  Orientation o;
  o.beta = 1.1;
  o.alpha = 0.4;
  const auto cx = oriented_cross_sections(p.k, p.nmax, t.tr, o, Stokes{1.0, 1.0, 0.0, 0.0});
  const auto cy = oriented_cross_sections(p.k, p.nmax, t.tr, o, Stokes{1.0, -1.0, 0.0, 0.0});
  const auto cu = oriented_cross_sections(p.k, p.nmax, t.tr, o, Stokes{2.0, 0.0, 0.0, 0.0});
  // Unpolarized light is the mean of two orthogonal linear polarizations, for any intensity
  REQUIRE(rel(cu.c.Cext, 0.5*(cx.c.Cext + cy.c.Cext)) < 1e-13);
  REQUIRE(rel(cu.c.Csca, 0.5*(cx.c.Csca + cy.c.Csca)) < 1e-13);
  // Polarization at +45 deg equals x polarization with the axis turned by -45 deg
  Orientation turned = o;
  turned.alpha = o.alpha - pi/4;
  const auto c45 = oriented_cross_sections(p.k, p.nmax, t.tr, o, Stokes{1.0, 0.0, 1.0, 0.0});
  const auto cxt = oriented_cross_sections(p.k, p.nmax, t.tr, turned, Stokes{1.0, 1.0, 0.0, 0.0});
  require_close(c45.c, cxt.c, 1e-12);
  // A mirror-symmetric axisymmetric particle has no circular dichroism
  REQUIRE(std::abs(cu.Kext[3]) < 1e-12*cu.Kext[0]);
  REQUIRE(std::abs(cu.Ksca[3]) < 1e-12*cu.Ksca[0]);
}

TEST_CASE("An isotropic orientation distribution gives the orientation average", "[oriented]") {
  const Params p = au_particle(std::make_shared<Spheroid>(30.0, 90.0), 650.0, 8, 30);
  const SolveTResult t = solve_t(p);
  Orientation iso;
  iso.beta = 0.7;
  iso.alpha = 0.2;
  // kappa = 1e-16: uniform to double precision
  iso.spread = 1e8;
  iso.n_gamma = 40;
  iso.n_psi = 48;
  for (const Stokes& st : {Stokes{1.0, 0.0, 0.0, 0.0}, Stokes{1.0, 1.0, 0.0, 0.0}, Stokes{1.0, 0.0, 0.6, 0.8}})
    require_close(oriented_cross_sections(p.k, p.nmax, t.tr, iso, st).c, t.oa, 1e-9);
  // A very narrow distribution is the aligned particle
  Orientation narrow;
  narrow.beta = 0.9;
  narrow.alpha = -0.5;
  Orientation fixed = narrow;
  narrow.spread = 1e-5;
  const Stokes st{1.0, 0.3, -0.4, 0.0};
  require_close(oriented_cross_sections(p.k, p.nmax, t.tr, narrow, st).c, oriented_cross_sections(p.k, p.nmax, t.tr, fixed, st).c, 1e-8);
}

TEST_CASE("Oriented spectra use the same T-matrix as the averages", "[oriented][spectrum]") {
  const std::vector<double> lambda{600.0, 700.0};
  std::vector<cdouble> n;
  for (double l : lambda) n.push_back(std::sqrt(eps_au(l)));
  const auto sp = SpectrumParams::from_index(std::make_shared<Spheroid>(30.0, 90.0), lambda, n, 1.33, 10, 40);
  Orientation o;
  o.beta = pi/2;
  const SpectrumResult r = solve_oriented_spectrum(sp, o, Stokes{1.0, 1.0, 0.0, 0.0});
  REQUIRE(r.oriented.size() == 2);
  for (std::size_t i = 0; i < lambda.size(); ++i) {
    const Params p = au_particle(std::make_shared<Spheroid>(30.0, 90.0), lambda[i], 10, 40);
    const SolveTResult t = solve_t(p);
    require_close(r.oa[i], t.oa, 1e-12);
    require_close(r.oriented[i].c, predefined(p, t, "KxEz"), 1e-12);
    // efficiencies use the volume-equivalent radius, as the orientation averages do
    REQUIRE(rel(r.oriented[i].c.Qext/r.oriented[i].c.Cext, r.oa[i].Qext/r.oa[i].Cext) < 1e-14);
  }
}

TEST_CASE("Chebyshev particles", "[geometry][chebyshev]") {
  REQUIRE_THROWS_AS(Chebyshev(10.0, 0.1, 3), std::invalid_argument);
  REQUIRE_THROWS_AS(Chebyshev(10.0, 1.0, 2), std::invalid_argument);
  const Chebyshev c(10.0, 0.2, 4);
  REQUIRE(std::abs(c.r(0.0) - 12.0) < 1e-12);
  REQUIRE(std::abs(c.r(pi/4) - 8.0) < 1e-12);
  // Mirror symmetry and the derivative
  REQUIRE(std::abs(c.r(0.3) - c.r(pi - 0.3)) < 1e-12);
  const double h = 1e-6;
  REQUIRE(std::abs(c.drdt(0.3) - (c.r(0.3 + h) - c.r(0.3 - h))/(2*h)) < 1e-6);
  // Volume against a fine midpoint rule in theta
  double v = 0.0;
  const int M = 200000;
  for (int i = 0; i < M; ++i) {
    const double t = (i + 0.5)*pi/M, r = c.r(t);
    v += r*r*r*std::sin(t);
  }
  v *= 2.0*pi/3.0*pi/M;
  REQUIRE(rel(c.volume(), v) < 1e-9);
  REQUIRE(rel(Chebyshev::from_rev(25.0, -0.15, 6).r_volume_equivalent(), 25.0) < 1e-12);
  // Undeformed: the generic solver gives the sphere of the spheroid algorithm
  const Params pc = au_particle(std::make_shared<Chebyshev>(20.0, 0.0, 2), 550.0, 8, 30);
  const Params ps = au_particle(std::make_shared<Spheroid>(40.0, 40.0), 550.0, 8, 30);
  require_close(solve_t(pc).oa, solve_t(ps).oa, 1e-9);
}
