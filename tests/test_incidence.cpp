#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <memory>

#include "named_incidence.hpp"
#include "thebes/materials.hpp"
#include "thebes/orientation.hpp"
#include "thebes/solve.hpp"

// The lab-frame incidence (wave along +z, E at psi from x, particle axis at (beta, alpha)) against the particle-frame incidences of
// SMARTIES, the aligned-particle code and the plane wave itself

using namespace thebes;

namespace {

double rel(double a, double b) { return std::abs(a - b)/std::abs(b); }

double max_diff(const VectorXcd& a, const VectorXcd& b) { return (a - b).cwiseAbs().maxCoeff()/b.cwiseAbs().maxCoeff(); }

Params gold_spheroid() {
  Params p;
  p.shape = std::make_shared<Spheroid>(30.0, 90.0);
  p.k = 2.0*pi*1.33/700.0;
  p.m = n_au(700.0)/1.33;
  p.nmax = 14;
  p.nquad = 40;
  return p;
}

}  // namespace

TEST_CASE("Particle axes: the default is the identity and z_p is the axis", "[incidence]") {
  CHECK((particle_axes(0.0, 0.0) - Eigen::Matrix3d::Identity()).norm() < 1e-15);
  const double b = 0.7, a = 1.1;
  const Eigen::Matrix3d R = particle_axes(b, a);
  CHECK((R.transpose()*R - Eigen::Matrix3d::Identity()).norm() < 1e-14);
  CHECK(std::abs(R.determinant() - 1.0) < 1e-14);
  CHECK((R.col(2) - Eigen::Vector3d(std::sin(b)*std::cos(a), std::sin(b)*std::sin(a), std::cos(b))).norm() < 1e-15);
}

TEST_CASE("A wave along the axis is the SMARTIES KzEx and KzEy incidence", "[incidence]") {
  Params p = gold_spheroid();
  const auto t = solve_t(p);
  for (const auto& [psi, name] : {std::pair{0.0, "KzEx"}, std::pair{pi/2, "KzEy"}}) {
    const auto lab = field_coefficients(p.nmax, t.tr, make_incident(Incidence{0.0, 0.0, psi}, p.nmax));
    const auto ref = field_coefficients(p.nmax, t.tr, thebes_test::named_incident(name, p.nmax));
    CHECK(max_diff(lab.ainc, ref.ainc) < 1e-14);
    CHECK(max_diff(lab.anm, ref.anm) < 1e-14);
    CHECK(max_diff(lab.bnm, ref.bnm) < 1e-14);
  }
}

TEST_CASE("Side-on axes give the SMARTIES KxEz and KxEy cross sections", "[incidence]") {
  Params p = gold_spheroid();
  // axis along x with E along x, and axis along y with E along x; turning both about z changes nothing
  for (const double g : {0.0, 0.4, 2.5}) {
    const auto xz = solve_fixed(p, Incidence{pi/2, g, g});
    const auto xy = solve_fixed(p, Incidence{pi/2, pi/2 + g, g});
    const auto rz = solve_fixed(p, thebes_test::named_incident("KxEz", p.nmax));
    const auto ry = solve_fixed(p, thebes_test::named_incident("KxEy", p.nmax));
    CHECK(rel(xz.fixed.Cext, rz.fixed.Cext) < 1e-13);
    CHECK(rel(xz.fixed.Csca, rz.fixed.Csca) < 1e-13);
    CHECK(rel(xy.fixed.Cext, ry.fixed.Cext) < 1e-13);
    CHECK(rel(xy.fixed.Csca, ry.fixed.Csca) < 1e-13);
  }
}

TEST_CASE("Fixed incidence equals an aligned particle in a linearly polarized beam", "[incidence]") {
  Params p = gold_spheroid();
  const auto t = solve_t(p);
  // psi = 0, pi/2, pi/4, -pi/4 are the Stokes vectors Q = 1, Q = -1, U = 1, U = -1
  const double psis[4] = {0.0, pi/2, pi/4, -pi/4};
  const Stokes st[4] = {{1, 1, 0, 0}, {1, -1, 0, 0}, {1, 0, 1, 0}, {1, 0, -1, 0}};
  for (const auto& [b, a] : {std::pair{0.0, 0.0}, std::pair{0.6, 1.3}, std::pair{pi/2, -0.8}, std::pair{2.4, 3.0}}) {
    Orientation o;
    o.beta = b;
    o.alpha = a;
    for (int i = 0; i < 4; ++i) {
      const auto f = fixed_cross_sections(p.k, field_coefficients(p.nmax, t.tr, make_incident(Incidence{b, a, psis[i]}, p.nmax)));
      const auto c = oriented_cross_sections(p.k, p.nmax, t.tr, o, st[i]).c;
      CHECK(rel(f.Cext, c.Cext) < 1e-12);
      CHECK(rel(f.Csca, c.Csca) < 1e-12);
    }
  }
}

TEST_CASE("Without a particle the lab field is the plane wave along z with E at psi from x", "[incidence]") {
  Params p;
  p.shape = std::make_shared<Spheroid>(20.0, 60.0);
  p.k = 0.05;
  p.m = 1.0;
  p.nmax = 12;
  p.nquad = 40;
  Options o;
  o.get_r = true;
  VectorXd x(4), y(4), z(4);
  x << 5.0, 20.0, 60.0, -2.0;
  y << -3.0, 10.0, 0.0, 1.0;
  z << 2.0, 40.0, -90.0, 25.0;
  for (const Incidence inc : {Incidence{}, Incidence{0.7, 1.1, 0.4}, Incidence{pi/2, 0.0, pi/2}, Incidence{2.9, -2.0, -1.0}}) {
    const auto r = solve_fixed(p, inc, o);
    const NearField nf = near_field(r.coeffs, inc, p.k, p.m, p.shape, x, y, z);
    double err = 0.0;
    for (Eigen::Index i = 0; i < x.size(); ++i) {
      const cdouble ph = std::exp(cdouble(0.0, p.k*z(i)));
      const Eigen::Vector3cd E = ph*Eigen::Vector3cd(std::cos(inc.psi), std::sin(inc.psi), 0.0);
      const Eigen::Vector3cd H = ph*Eigen::Vector3cd(-std::sin(inc.psi), std::cos(inc.psi), 0.0);
      err = std::max({err, (nf.E.col(i) - E).norm(), (nf.H.col(i) - H).norm()});
    }
    CHECK(err < 1e-5);  // the surface integral close to the particle is accurate to about 1e-6
  }
}

TEST_CASE("Turning the particle and the polarization about the beam turns the near field", "[incidence]") {
  Params p = gold_spheroid();
  p.nmax = 12;
  Options o;
  o.get_r = true;
  const double b = 0.8, a = 0.3, psi = 0.5, g = 1.2;
  VectorXd x(3), y(3), z(3);
  x << 40.0, -10.0, 70.0;
  y << 5.0, 55.0, -20.0;
  z << -30.0, 20.0, 10.0;
  const Eigen::Matrix3d Rz = particle_axes(0.0, g);
  VectorXd xr(3), yr(3), zr(3);
  for (int i = 0; i < 3; ++i) {
    const Eigen::Vector3d q = Rz*Eigen::Vector3d(x(i), y(i), z(i));
    xr(i) = q(0);
    yr(i) = q(1);
    zr(i) = q(2);
  }
  const Incidence i0{b, a, psi}, i1{b, a + g, psi + g};
  const auto r0 = solve_fixed(p, i0, o), r1 = solve_fixed(p, i1, o);
  const NearField f0 = near_field(r0.coeffs, i0, p.k, p.m, p.shape, x, y, z);
  const NearField f1 = near_field(r1.coeffs, i1, p.k, p.m, p.shape, xr, yr, zr);
  const MatrixXcd E0 = Rz.cast<cdouble>()*f0.E;
  CHECK((f1.E - E0).cwiseAbs().maxCoeff() < 1e-9*E0.cwiseAbs().maxCoeff());
}

TEST_CASE("The lab-frame near field of a sphere does not depend on the axis", "[incidence]") {
  Params p;
  p.shape = std::make_shared<Spheroid>(60.0, 60.0);
  p.k = 2.0*pi*1.33/600.0;
  p.m = n_au(600.0)/1.33;
  p.nmax = 14;
  p.nquad = 40;
  Options o;
  o.get_r = true;
  VectorXd x(3), y(3), z(3);
  x << 45.0, 0.0, 10.0;
  y << 0.0, -38.0, 15.0;
  z << 10.0, 5.0, -50.0;
  const auto r0 = solve_fixed(p, Incidence{}, o);
  const NearField f0 = near_field(r0.coeffs, Incidence{}, p.k, p.m, p.shape, x, y, z);
  const Incidence inc{1.1, -0.6, 0.0};
  const auto r1 = solve_fixed(p, inc, o);
  const NearField f1 = near_field(r1.coeffs, inc, p.k, p.m, p.shape, x, y, z);
  CHECK((f1.E - f0.E).cwiseAbs().maxCoeff() < 1e-9*f0.E.cwiseAbs().maxCoeff());
  CHECK((f1.H - f0.H).cwiseAbs().maxCoeff() < 1e-9*f0.H.cwiseAbs().maxCoeff());
}
