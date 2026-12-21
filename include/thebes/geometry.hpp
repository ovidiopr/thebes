#pragma once

#include <memory>
#include <string>
#include <vector>

#include "thebes/types.hpp"

namespace thebes {

// Axisymmetric particle shape r(theta) with mirror symmetry about the xy plane; deriving new shapes is not supported in 1.x
class Shape {
 public:
  virtual ~Shape() = default;
  // Radial distance of the surface at polar angle theta
  virtual double r(double theta) const = 0;
  // Derivative dr/dtheta
  virtual double drdt(double theta) const = 0;
  // Particle volume
  virtual double volume() const = 0;
  // Particle surface area
  virtual double surface_area() const = 0;
  // Maximum of r(theta)
  virtual double r_max() const = 0;
  // Minimum of r(theta)
  virtual double r_min() const = 0;
  // Angles in (0, pi/2) where r(theta) is not smooth, used to split the quadrature
  virtual std::vector<double> breakpoints() const { return {}; }
  // True if the stable spheroid algorithm of Somerville et al. (JQSRT 2013) applies
  virtual bool is_spheroid() const { return false; }
  // Short description for logs
  virtual std::string name() const = 0;
  // Aspect ratio max(r)/min(r)
  double aspect_ratio() const { return r_max()/r_min(); }
  // Radius of the volume-equivalent sphere
  double r_volume_equivalent() const;
  // Radius of the surface-equivalent sphere
  double r_surface_equivalent() const;
};

using ShapePtr = std::shared_ptr<const Shape>;

// Spheroid of transverse diameter (along x and y) and length along the symmetry axis z; the aspect ratio length/diameter is
// larger than 1 for prolate and smaller than 1 for oblate spheroids
class Spheroid final : public Shape {
 public:
  Spheroid(double diameter, double length);
  // From the volume-equivalent radius and the aspect ratio length/diameter
  static Spheroid from_rev(double r_v, double aspect);
  double r(double theta) const override;
  double drdt(double theta) const override;
  double volume() const override;
  double surface_area() const override;
  double r_max() const override;
  double r_min() const override;
  bool is_spheroid() const override { return true; }
  std::string name() const override;
  double diameter() const { return 2.0*a_; }
  double length() const { return 2.0*c_; }
  double aspect() const { return c_/a_; }
  // semi-axes, transverse and along z
  double a() const { return a_; }
  double c() const { return c_; }

 private:
  double a_, c_;
};

// Nanorod: cylinder of diameter D capped at both ends by half-spheroids of height h_cap (along the axis) and diameter D, of total
// length L (caps included); h_cap = 0 gives flat ends and h_cap = D/2 hemispheres
class Nanorod final : public Shape {
 public:
  // From the diameter, the total length and the cap height (0 <= cap_height <= length/2)
  Nanorod(double diameter, double length, double cap_height);
  // From the volume-equivalent radius, the aspect ratio length/diameter and the cap aspect ratio cap_height/radius
  // (0 <= cap_aspect <= aspect)
  static Nanorod from_rev(double r_v, double aspect, double cap_aspect);
  double r(double theta) const override;
  double drdt(double theta) const override;
  double volume() const override;
  double surface_area() const override;
  double r_max() const override;
  double r_min() const override;
  std::vector<double> breakpoints() const override;
  std::string name() const override;
  double diameter() const { return 2.0*A_; }
  double length() const { return 2.0*H_; }
  double cap_height() const { return He_; }
  double aspect() const { return H_/A_; }
  double cap_aspect() const { return He_/A_; }
  // Angle of the cylinder-cap junction, atan(A/Hc)
  double corner_angle() const;

 private:
  double A_, H_, He_, Hc_;
};

// Chebyshev particle r(theta) = r0 (1 + eps T_n(cos theta)) = r0 (1 + eps cos(n theta)) (Mishchenko NP = n > 0); only even n,
// which keeps the mirror symmetry the solvers need
class Chebyshev final : public Shape {
 public:
  Chebyshev(double r0, double eps, int n);
  // From the volume-equivalent radius, as in Mishchenko's codes
  static Chebyshev from_rev(double r_v, double eps, int n);
  double r(double theta) const override;
  double drdt(double theta) const override;
  double volume() const override;
  double surface_area() const override;
  double r_max() const override;
  double r_min() const override;
  std::string name() const override;
  double r0() const { return r0_; }
  double eps() const { return eps_; }
  int degree() const { return n_; }

 private:
  double r0_, eps_;
  int n_;
};

// Quadrature type for the theta integrals
enum class ThetaGrid { Gauss, Points };

// Geometry sampled at quadrature nodes on (0, pi/2) or at given angles
struct Geometry {
  ShapePtr shape;
  VectorXd theta;    // [T] angles
  VectorXd wTheta;   // [T] weights for integrals over cos(theta), doubled for the half range
  VectorXd r;        // [T] r(theta)
  VectorXd drdt;     // [T] dr/dtheta
  int nquad = 0;  // number of angles
  double h = 1.0;    // aspect ratio
  double r_v = 0.0;  // volume-equivalent radius
  ThetaGrid grid = ThetaGrid::Gauss;
};

// Gauss quadrature on (0, pi/2) with nquad points, split at the shape breakpoints
Geometry make_geometry(const ShapePtr& shape, int nquad);

// Geometry at given angles (no quadrature weights)
Geometry make_geometry_at(const ShapePtr& shape, const VectorXd& theta);

// Extends a half-range geometry to (0, pi) by mirror symmetry
Geometry mirror_to_full_range(const Geometry& g);

}  // namespace thebes
