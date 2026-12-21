#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <memory>

#include "thebes/geometry.hpp"

using namespace thebes;

namespace {

// Volume and area by trapezoidal integration of r(theta) over (0, pi), with a fine grid
void integrate_shape(const Shape& sh, double& V, double& S) {
  const int n = 400000;
  V = 0.0;
  S = 0.0;
  const double h = pi/n;
  for (int i = 0; i <= n; ++i) {
    const double t = i*h, w = (i == 0 || i == n) ? 0.5 : 1.0;
    const double r = sh.r(t), d = sh.drdt(t);
    V += w*2.0*pi/3.0*r*r*r*std::sin(t)*h;
    S += w*2.0*pi*r*std::sin(t)*std::sqrt(r*r + d*d)*h;
  }
}

}  // namespace

TEST_CASE("Spheroid r, dr/dtheta, volume, area", "[geometry]") {
  for (auto [a, c] : {std::pair{1.0, 3.0}, std::pair{4.0, 1.5}, std::pair{2.0, 2.0}}) {
    const Spheroid sp(2.0*a, 2.0*c);
    for (double t : {0.1, 0.7, 1.3}) {
      const double h = 1e-6;
      CHECK(std::abs((sp.r(t + h) - sp.r(t - h))/(2*h) - sp.drdt(t)) < 1e-7*a);
    }
    double V, S;
    integrate_shape(sp, V, S);
    CHECK(std::abs(V/sp.volume() - 1.0) < 1e-8);
    CHECK(std::abs(S/sp.surface_area() - 1.0) < 1e-8);
  }
}

TEST_CASE("Nanorod geometry is continuous with correct derivative, volume and area", "[geometry][nanorod]") {
  // prolate caps, oblate caps, spherical caps, flat ends (cylinder)
  for (auto [A, H, He] : {std::tuple{1.0, 4.0, 1.5}, std::tuple{1.0, 3.0, 0.4}, std::tuple{2.0, 5.0, 2.0}, std::tuple{1.0, 2.5, 0.0}}) {
    const Nanorod rod(2.0*A, 2.0*H, He);
    const double tc = rod.corner_angle();
    CHECK(std::abs(rod.r(tc - 1e-12) - rod.r(tc + 1e-12)) < 1e-9);
    CHECK(std::abs(rod.r(0.0) - H) < 1e-12);
    CHECK(std::abs(rod.r(pi/2) - A) < 1e-12);
    for (double t : {0.05, tc*0.5, tc + 0.5*(pi/2 - tc), 1.5, pi - 0.3}) {
      const double h = 1e-6;
      CHECK(std::abs((rod.r(t + h) - rod.r(t - h))/(2*h) - rod.drdt(t)) < 1e-6*H);
    }
    double V, S;
    integrate_shape(rod, V, S);
    INFO("A=" << A << " H=" << H << " He=" << He << " V=" << V << " S=" << S);
    CHECK(std::abs(V/rod.volume() - 1.0) < 1e-6);
    CHECK(std::abs(S/rod.surface_area() - 1.0) < 1e-6);
  }
}

TEST_CASE("Nanorod from r_v reproduces the volume-equivalent radius and the aspect ratios", "[geometry][nanorod]") {
  for (auto [ar, cap] : {std::pair{4.0, 0.8}, std::pair{2.0, 0.0}, std::pair{1.0, 1.0}, std::pair{6.0, 2.5}}) {
    const Nanorod rod = Nanorod::from_rev(10.0, ar, cap);
    CHECK(std::abs(rod.r_volume_equivalent() - 10.0) < 1e-12);
    CHECK(std::abs(rod.length()/rod.diameter() - ar) < 1e-14);
    CHECK(std::abs(rod.aspect() - ar) < 1e-14);
    CHECK(std::abs(2.0*rod.cap_height()/rod.diameter() - cap) < 1e-14);
    CHECK(std::abs(rod.cap_aspect() - cap) < 1e-14);
  }
  // a rod whose caps meet is the spheroid of the same length and diameter
  const Nanorod whole = Nanorod::from_rev(10.0, 2.0, 2.0);
  const Spheroid same(whole.diameter(), whole.length());
  CHECK(std::abs(whole.volume()/same.volume() - 1.0) < 1e-14);
  CHECK_THROWS(Nanorod::from_rev(10.0, 2.0, 2.5));
  CHECK_THROWS(Nanorod(20.0, 30.0, 16.0));
}

TEST_CASE("Spheroid from r_v reproduces the volume-equivalent radius and the aspect ratio", "[geometry]") {
  for (double ar : {0.25, 1.0, 3.0}) {
    const Spheroid sp = Spheroid::from_rev(12.0, ar);
    CHECK(std::abs(sp.r_volume_equivalent() - 12.0) < 1e-12);
    CHECK(std::abs(sp.length()/sp.diameter() - ar) < 1e-14);
    CHECK(std::abs(sp.aspect() - ar) < 1e-14);
  }
  const Spheroid sp(30.0, 90.0);
  CHECK(sp.a() == 15.0);
  CHECK(sp.c() == 45.0);
  CHECK_THROWS(Spheroid(0.0, 1.0));
}

TEST_CASE("Piecewise quadrature integrates smooth functions on each segment", "[geometry][nanorod]") {
  auto rod = std::make_shared<Nanorod>(2.0, 8.0, 1.0);
  const Geometry g = make_geometry(rod, 120);
  CHECK(g.nquad == 120);
  CHECK(std::abs(g.wTheta.sum() - 2.0) < 1e-13);
  // integral of cos^2 over cos(theta) in (0,1), doubled
  CHECK(std::abs((g.wTheta.array()*g.theta.array().cos().square()).sum() - 2.0/3.0) < 1e-13);
  for (int i = 1; i < g.nquad; ++i) CHECK(g.theta(i) > g.theta(i - 1));
}
