#include "thebes/geometry.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>

#include "thebes/quadrature.hpp"

namespace thebes {

double Shape::r_volume_equivalent() const { return std::cbrt(3.0*volume()/(4.0*pi)); }

double Shape::r_surface_equivalent() const { return std::sqrt(surface_area()/(4.0*pi)); }

// ---------------------------------------------------------------- Spheroid

Spheroid::Spheroid(double diameter, double length) : a_(0.5*diameter), c_(0.5*length) {
  if (!(diameter > 0.0) || !(length > 0.0) || !std::isfinite(diameter) || !std::isfinite(length))
    throw std::invalid_argument("Spheroid: diameter and length must be positive and finite");
}

Spheroid Spheroid::from_rev(double r_v, double aspect) {
  if (!(r_v > 0.0) || !(aspect > 0.0) || !std::isfinite(r_v) || !std::isfinite(aspect))
    throw std::invalid_argument("Spheroid: r_v and the aspect ratio must be positive and finite");
  // V = 4 pi a^2 c/3 = 4 pi r_v^3/3 with c = aspect a
  const double a = r_v/std::cbrt(aspect);
  return Spheroid(2.0*a, 2.0*aspect*a);
}

double Spheroid::r(double theta) const {
  const double st = std::sin(theta)/a_, ct = std::cos(theta)/c_;
  return 1.0/std::sqrt(st*st + ct*ct);
}

double Spheroid::drdt(double theta) const {
  const double rr = r(theta);
  return (1.0/(c_*c_) - 1.0/(a_*a_))*std::sin(theta)*std::cos(theta)*rr*rr*rr;
}

double Spheroid::volume() const { return 4.0/3.0*pi*a_*a_*c_; }

double Spheroid::surface_area() const {
  if (a_ == c_) return 4.0*pi*a_*a_;
  if (c_ > a_) {
    const double e = std::sqrt(1.0 - a_*a_/(c_*c_));
    return 2.0*pi*a_*a_*(1.0 + c_/(a_*e)*std::asin(e));
  }
  const double e = std::sqrt(1.0 - c_*c_/(a_*a_));
  return 2.0*pi*a_*a_*(1.0 + (1.0 - e*e)/e*std::atanh(e));
}

double Spheroid::r_max() const { return std::max(a_, c_); }

double Spheroid::r_min() const { return std::min(a_, c_); }

std::string Spheroid::name() const {
  std::ostringstream os;
  os << "spheroid diameter=" << 2.0*a_ << " length=" << 2.0*c_;
  return os.str();
}

// ---------------------------------------------------------------- Nanorod

Nanorod::Nanorod(double diameter, double length, double cap_height)
    : A_(0.5*diameter), H_(0.5*length), He_(cap_height), Hc_(0.5*length - cap_height) {
  if (!(A_ > 0.0) || !(H_ > 0.0) || !std::isfinite(A_) || !std::isfinite(H_))
    throw std::invalid_argument("Nanorod: diameter and length must be positive and finite");
  if (!(He_ >= 0.0) || !(Hc_ >= 0.0)) throw std::invalid_argument("Nanorod: need 0 <= cap_height <= length/2");
}

Nanorod Nanorod::from_rev(double r_v, double aspect, double cap_aspect) {
  if (!(r_v > 0.0) || !(aspect > 0.0) || !std::isfinite(r_v) || !std::isfinite(aspect))
    throw std::invalid_argument("Nanorod: r_v and the aspect ratio must be positive and finite");
  if (!(cap_aspect >= 0.0) || !(cap_aspect <= aspect)) throw std::invalid_argument("Nanorod: need 0 <= cap_aspect <= aspect");
  // V = pi A^2 (2 Hc + 4 He/3) = 4 pi r_v^3/3 with H = aspect A, He = cap_aspect A and Hc = H - He
  const double A = r_v*std::cbrt(2.0/(3.0*aspect - cap_aspect));
  return Nanorod(2.0*A, 2.0*aspect*A, cap_aspect*A);
}

double Nanorod::corner_angle() const { return std::atan2(A_, Hc_); }

double Nanorod::r(double theta) const {
  // use mirror symmetry so that the formulas apply on [0, pi/2]
  double t = std::fmod(std::abs(theta), 2.0*pi);
  if (t > pi) t = 2.0*pi - t;
  if (t > pi/2) t = pi - t;
  const double co = std::cos(t), si = std::sin(t);
  if (Hc_*si > A_*co) return A_/si;
  if (He_ == 0.0) return Hc_/co;
  // intersection of the ray with the cap ellipse centered at z = Hc
  const double epse = He_/A_, epsc = Hc_/A_;
  const double alpha = std::sqrt((epse*epse - epsc*epsc)*si*si + co*co);
  const double beta = epse*epse*si*si + co*co;
  return (Hc_*co + He_*alpha)/beta;
}

double Nanorod::drdt(double theta) const {
  double t = std::fmod(std::abs(theta), 2.0*pi);
  double sgn = (theta < 0.0) ? -1.0 : 1.0;
  if (t > pi) { t = 2.0*pi - t; sgn = -sgn; }
  if (t > pi/2) { t = pi - t; sgn = -sgn; }
  const double co = std::cos(t), si = std::sin(t);
  const double rr = r(t);
  double dlnr;
  if (Hc_*si > A_*co) {
    dlnr = -co/si;
  } else if (He_ == 0.0) {
    dlnr = si/co;
  } else {
    // amos-try rsp_nanorod with the sign flipped to give +(dr/dtheta)/r
    const double epse = He_/A_, epsc = Hc_/A_;
    const double alpha = std::sqrt((epse*epse - epsc*epsc)*si*si + co*co);
    const double beta = epse*epse*si*si + co*co;
    dlnr = (-alpha*Hc_*si + He_*(epse*epse - epsc*epsc - 1.0)*si*co)/(He_*alpha*alpha + alpha*Hc_*co) -
           2.0*(epse*epse - 1.0)*si*co/beta;
  }
  return sgn*dlnr*rr;
}

double Nanorod::volume() const { return pi*A_*A_*(2.0*Hc_ + 4.0/3.0*He_); }

double Nanorod::surface_area() const {
  // cylinder side plus two half-spheroid caps (corrected oblate-cap formula, see amos-try radii_ratio_nanorod)
  const double side = 4.0*pi*A_*Hc_;
  double caps;
  const double epse = He_/A_;
  if (epse <= 1e-6) {
    caps = 2.0*pi*A_*A_;
  } else if (std::abs(epse - 1.0) <= 1e-6) {
    caps = 4.0*pi*A_*A_;
  } else if (epse > 1.0) {
    const double e = std::sqrt(1.0 - 1.0/(epse*epse));
    caps = 2.0*pi*A_*A_*(1.0 + epse*std::asin(e)/e);
  } else {
    const double e = std::sqrt(1.0 - epse*epse);
    caps = 2.0*pi*A_*A_*(1.0 + epse*epse*std::atanh(e)/e);
  }
  return side + caps;
}

double Nanorod::r_max() const { return std::max(H_, A_); }

double Nanorod::r_min() const {
  // minimum over theta of r: either A (equator) or H (pole), or inside the cap for flat caps
  double rmin = std::min(A_, H_);
  for (int i = 0; i <= 2000; ++i) rmin = std::min(rmin, r(i*(pi/2)/2000.0));
  return rmin;
}

std::vector<double> Nanorod::breakpoints() const {
  if (Hc_ <= 0.0) return {};
  return {corner_angle()};
}

std::string Nanorod::name() const {
  std::ostringstream os;
  os << "nanorod diameter=" << 2.0*A_ << " length=" << 2.0*H_ << " cap_height=" << He_;
  return os.str();
}

// ---------------------------------------------------------------- Chebyshev

Chebyshev::Chebyshev(double r0, double eps, int n) : r0_(r0), eps_(eps), n_(n) {
  if (!(r0 > 0.0)) throw std::invalid_argument("Chebyshev: r0 must be positive");
  if (!(std::abs(eps) < 1.0)) throw std::invalid_argument("Chebyshev: the deformation |eps| must be smaller than 1");
  if (n < 2 || n % 2 != 0) throw std::invalid_argument("Chebyshev: the degree n must be even and at least 2 (mirror symmetry)");
}

Chebyshev Chebyshev::from_rev(double r_v, double eps, int n) {
  const Chebyshev unit(1.0, eps, n);
  return Chebyshev(r_v/std::cbrt(3.0*unit.volume()/(4.0*pi)), eps, n);
}

double Chebyshev::r(double theta) const { return r0_*(1.0 + eps_*std::cos(n_*theta)); }

double Chebyshev::drdt(double theta) const { return -r0_*eps_*n_*std::sin(n_*theta); }

double Chebyshev::volume() const {
  // V = 2 pi/3*integral of r^3 over cos(theta); r^3 is a polynomial of degree 3n in cos(theta), so the rule is exact
  const GaussLegendre gl = gauss_legendre(3*n_/2 + 4);
  double v = 0.0;
  for (Eigen::Index i = 0; i < gl.x.size(); ++i) {
    const double rr = r(std::acos(gl.x(i)));
    v += gl.w(i)*rr*rr*rr;
  }
  return 2.0*pi/3.0*v;
}

double Chebyshev::surface_area() const {
  // S = 2 pi*integral of r sin(theta) sqrt(r^2 + r'^2) over theta in (0, pi)
  const GaussLegendre gl = gauss_legendre(std::max(200, 40*n_), 0.0, pi);
  double s = 0.0;
  for (Eigen::Index i = 0; i < gl.x.size(); ++i) {
    const double t = gl.x(i), rr = r(t), dr = drdt(t);
    s += gl.w(i)*rr*std::sin(t)*std::sqrt(rr*rr + dr*dr);
  }
  return 2.0*pi*s;
}

double Chebyshev::r_max() const { return r0_*(1.0 + std::abs(eps_)); }

double Chebyshev::r_min() const { return r0_*(1.0 - std::abs(eps_)); }

std::string Chebyshev::name() const {
  std::ostringstream os;
  os << "chebyshev r0=" << r0_ << " eps=" << eps_ << " n=" << n_;
  return os.str();
}

// ---------------------------------------------------------------- Geometry

namespace {

void fill_shape(Geometry& g) {
  const auto T = g.theta.size();
  g.r.resize(T);
  g.drdt.resize(T);
  for (Eigen::Index i = 0; i < T; ++i) {
    g.r(i) = g.shape->r(g.theta(i));
    g.drdt(i) = g.shape->drdt(g.theta(i));
  }
  g.nquad = static_cast<int>(T);
  g.h = g.shape->aspect_ratio();
  g.r_v = g.shape->r_volume_equivalent();
}

}  // namespace

Geometry make_geometry(const ShapePtr& shape, int nquad) {
  if (!shape) throw std::invalid_argument("make_geometry: null shape");
  if (nquad < 1) throw std::invalid_argument("make_geometry: nquad must be >= 1");
  Geometry g;
  g.shape = shape;
  g.grid = ThetaGrid::Gauss;
  const std::vector<double> bp = shape->breakpoints();
  if (bp.empty()) {
    // integrands are even in cos(theta): fold a 2n-point rule on (-1, 1) onto (0, 1)
    const GaussLegendre gl = gauss_legendre(2*nquad);
    g.theta = gl.x.head(nquad).array().acos();
    g.wTheta = 2.0*gl.w.head(nquad);
  } else {
    // piecewise Gauss in cos(theta) on each smooth segment of (0, pi/2), points shared in proportion to the angle but with at least
    // 1/(2 nseg) of them on each segment: the short end caps of elongated rods need far more than their share of the angle
    std::vector<double> edges{0.0};
    for (double b : bp) edges.push_back(b);
    edges.push_back(pi/2);
    const int nseg = static_cast<int>(edges.size()) - 1;
    std::vector<int> npts(nseg);
    int used = 0;
    for (int k = 0; k < nseg; ++k) {
      const double share = std::max((edges[k + 1] - edges[k])/(pi/2), 0.5/nseg);
      npts[k] = std::max(4, static_cast<int>(std::lround(nquad*share)));
      used += npts[k];
    }
    npts[nseg - 1] = std::max(4, npts[nseg - 1] + nquad - used);
    std::vector<double> th, wt;
    for (int k = 0; k < nseg; ++k) {
      const GaussLegendre gl = gauss_legendre(npts[k], std::cos(edges[k + 1]), std::cos(edges[k]));
      for (int i = 0; i < npts[k]; ++i) {
        th.push_back(std::acos(gl.x(i)));
        wt.push_back(2.0*gl.w(i));
      }
    }
    std::vector<std::size_t> idx(th.size());
    for (std::size_t i = 0; i < idx.size(); ++i) idx[i] = i;
    std::sort(idx.begin(), idx.end(), [&](std::size_t a, std::size_t b) { return th[a] < th[b]; });
    g.theta.resize(static_cast<Eigen::Index>(th.size()));
    g.wTheta.resize(static_cast<Eigen::Index>(th.size()));
    for (std::size_t i = 0; i < idx.size(); ++i) {
      g.theta(static_cast<Eigen::Index>(i)) = th[idx[i]];
      g.wTheta(static_cast<Eigen::Index>(i)) = wt[idx[i]];
    }
  }
  fill_shape(g);
  return g;
}

Geometry make_geometry_at(const ShapePtr& shape, const VectorXd& theta) {
  if (!shape) throw std::invalid_argument("make_geometry_at: null shape");
  Geometry g;
  g.shape = shape;
  g.grid = ThetaGrid::Points;
  g.theta = theta;
  g.wTheta = VectorXd::Zero(theta.size());
  fill_shape(g);
  return g;
}

Geometry mirror_to_full_range(const Geometry& g) {
  // theta -> pi - theta keeps r, flips dr/dtheta and shares each weight between the two halves
  const Eigen::Index T = g.theta.size();
  Geometry f = g;
  f.theta.resize(2*T);
  f.wTheta.resize(2*T);
  f.r.resize(2*T);
  f.drdt.resize(2*T);
  f.theta << g.theta, (pi - g.theta.reverse().array()).matrix();
  f.wTheta << g.wTheta/2.0, g.wTheta.reverse()/2.0;
  f.r << g.r, g.r.reverse();
  f.drdt << g.drdt, -g.drdt.reverse();
  f.nquad = static_cast<int>(2*T);
  return f;
}

}  // namespace thebes
