#include "thebes/fields.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>

#include "thebes/angular.hpp"
#include "thebes/parallel.hpp"
#include "thebes/special.hpp"

namespace thebes {

FieldByM vsh_field(cdouble k, const VectorXcd& anm, const VectorXcd& bnm, int nmax, const VectorXd& r, const VectorXd& theta,
                   bool outgoing) {
  // E = sum a_nm N_nm + b_nm M_nm with the VSHs of Mishchenko et al. (2002), Eqs. C.19-C.20, split by m
  const Eigen::Index T = theta.size();
  FieldByM E;
  E.Er = E.Et = E.Ef = MatrixXcd::Zero(2*nmax + 1, T);
  const PiTau ang = pi_tau(nmax, ArrayXd(theta.array()));
  std::vector<cdouble> z0(nmax + 1), z1(nmax + 1), z2(nmax + 1);
  for (Eigen::Index t = 0; t < T; ++t) {
    if (!(r(t) > 0.0) || !std::isfinite(r(t))) throw std::invalid_argument("vsh_field: r must be positive and finite");
    // z_n(kr), z_n/kr and [kr z_n]'/kr from the Riccati-Bessel functions
    const cdouble rho = k*r(t);
    const auto rb = special::riccati_bessel<double>(rho, nmax, outgoing);
    const auto& u = outgoing ? rb.zeta : rb.psi;
    for (int n = 1; n <= nmax; ++n) {
      z0[n] = u[n]/rho;
      z1[n] = z0[n]/rho;
      z2[n] = u[n - 1]/rho - double(n)*z1[n];
    }
    const double st = std::sin(theta(t));
    for (int m = -nmax; m <= nmax; ++m) {
      cdouble er = 0.0, et = 0.0, ef = 0.0;
      for (int n = std::max(std::abs(m), 1); n <= nmax; ++n) {
        const int p = p_index(n, m);
        const double dn = std::sqrt((2.0*n + 1.0)/(4.0*pi*n*(n + 1.0)));
        const double pim = ang.Pi(t, p), tau = ang.Tau(t, p);
        const double d0m = m == 0 ? ang.P0(t, n - 1) : pim*st/m;
        // M_mn = d_n z_n C_mn and N_mn = d_n [n(n+1) z_n/kr P_mn + [kr z_n]'/kr B_mn], C = (i pi, -tau), B = (tau, i pi)
        er += dn*n*(n + 1.0)*z1[n]*d0m*anm(p);
        et += dn*(I*pim*z0[n]*bnm(p) + tau*z2[n]*anm(p));
        ef += dn*(-tau*z0[n]*bnm(p) + I*pim*z2[n]*anm(p));
      }
      const double sg = m % 2 ? -1.0 : 1.0;
      E.Er(m + nmax, t) = sg*er;
      E.Et(m + nmax, t) = sg*et;
      E.Ef(m + nmax, t) = sg*ef;
    }
  }
  return E;
}

SurfaceField surface_field(const FieldCoefficients& f, double k, cdouble m, const Geometry& g) {
  if (!f.has_internal) throw std::invalid_argument("surface_field: internal field coefficients (R matrix) are required");
  const int N = f.nmax;
  const Eigen::Index T = g.theta.size(), M = 2*N + 1;
  SurfaceField sf;
  sf.theta = g.theta;
  sf.r = g.r;
  sf.E = vsh_field(k*m, f.dnm, f.cnm, N, g.r, g.theta, false);
  // outside the surface: tangential E continuous, normal E scaled by m^2; normal n = (r, -dr/dtheta)/|.|
  const cdouble jump = m*m - 1.0;
  for (Eigen::Index t = 0; t < T; ++t) {
    const double len = std::hypot(g.r(t), g.drdt(t)), nr = g.r(t)/len, nt = -g.drdt(t)/len;
    for (Eigen::Index j = 0; j < M; ++j) {
      const cdouble en = jump*(nr*sf.E.Er(j, t) + nt*sf.E.Et(j, t));
      sf.E.Er(j, t) += en*nr;
      sf.E.Et(j, t) += en*nt;
    }
  }
  if (g.grid != ThetaGrid::Gauss) return sf;
  // averages over the surface, dS = 2 pi r sqrt(r^2 + r'^2) d(cos theta); the phi average uses Parseval's theorem
  VectorXd w(T);
  for (Eigen::Index t = 0; t < T; ++t) w(t) = 2.0*pi*g.r(t)*std::hypot(g.r(t), g.drdt(t))*g.wTheta(t);
  sf.area = w.sum();
  w /= sf.area;
  // exp(i m phi_k) on P equally spaced azimuths for <|E|>
  const Eigen::Index P = 4*M;
  MatrixXcd phase(P, M);
  for (Eigen::Index i = 0; i < P; ++i)
    for (Eigen::Index j = 0; j < M; ++j) phase(i, j) = std::exp(I*(double(j - N)*2.0*pi*double(i)/double(P)));
  double e2 = 0, en2 = 0, e4 = 0, e1 = 0;
  for (Eigen::Index t = 0; t < T; ++t) {
    const double len = std::hypot(g.r(t), g.drdt(t)), nr = g.r(t)/len, nt = -g.drdt(t)/len;
    // |E|^2(phi) = sum_q Y_q exp(i q phi) with Y_q = sum_m E_m . conj(E_{m-q}), so <|E|^4> = sum_q |Y_q|^2
    VectorXcd Y = VectorXcd::Zero(M);
    for (Eigen::Index q = 0; q < M; ++q)
      for (Eigen::Index j = q; j < M; ++j)
        Y(q) += sf.E.Er(j, t)*std::conj(sf.E.Er(j - q, t)) + sf.E.Et(j, t)*std::conj(sf.E.Et(j - q, t)) +
                sf.E.Ef(j, t)*std::conj(sf.E.Ef(j - q, t));
    double perp = 0.0, quart = std::norm(Y(0));
    for (Eigen::Index j = 0; j < M; ++j) perp += std::norm(nr*sf.E.Er(j, t) + nt*sf.E.Et(j, t));
    for (Eigen::Index q = 1; q < M; ++q) quart += 2.0*std::norm(Y(q));
    const ArrayXd a2 = (phase*sf.E.Er.col(t)).array().abs2() + (phase*sf.E.Et.col(t)).array().abs2() + (phase*sf.E.Ef.col(t)).array().abs2();
    const double mean_abs = a2.sqrt().mean();
    e2 += Y(0).real()*w(t);
    en2 += perp*w(t);
    e4 += quart*w(t);
    e1 += mean_abs*w(t);
  }
  sf.E2 = e2;
  sf.E2perp = en2;
  sf.E2par = e2 - en2;
  sf.E4 = e4;
  sf.Eabs = e1;
  sf.has_averages = true;
  return sf;
}

SurfaceField surface_field(const FieldCoefficients& f, double k, cdouble m, const ShapePtr& shape, int nquad) {
  return surface_field(f, k, m, mirror_to_full_range(make_geometry(shape, nquad)));
}

MatrixXcd field_for_phi(const FieldByM& E, double phi0) {
  const int N = static_cast<int>(E.Er.rows() - 1)/2;
  VectorXcd ph(2*N + 1);
  for (int m = -N; m <= N; ++m) ph(m + N) = std::exp(I*(double(m)*phi0));
  MatrixXcd out(3, E.Er.cols());
  out.row(0) = ph.transpose()*E.Er;
  out.row(1) = ph.transpose()*E.Et;
  out.row(2) = ph.transpose()*E.Ef;
  return out;
}

MatrixXd theta_dep_intensity(const FieldByM& E, const std::vector<double>& phi0) {
  MatrixXd out(static_cast<Eigen::Index>(phi0.size()), E.Er.cols());
  for (std::size_t i = 0; i < phi0.size(); ++i) out.row(static_cast<Eigen::Index>(i)) = field_for_phi(E, phi0[i]).cwiseAbs2().colwise().sum();
  return out;
}

namespace {

// Column col of a field by azimuthal order summed at phi, in Cartesian components
Eigen::Vector3cd cartesian(const FieldByM& F, Eigen::Index col, double theta, double phi) {
  const int N = static_cast<int>(F.Er.rows() - 1)/2;
  cdouble er = 0.0, et = 0.0, ef = 0.0;
  for (int m = -N; m <= N; ++m) {
    const cdouble ph = std::polar(1.0, double(m)*phi);
    er += F.Er(m + N, col)*ph;
    et += F.Et(m + N, col)*ph;
    ef += F.Ef(m + N, col)*ph;
  }
  const double st = std::sin(theta), ct = std::cos(theta), sp = std::sin(phi), cp = std::cos(phi);
  return {er*st*cp + et*ct*cp - ef*sp, er*st*sp + et*ct*sp + ef*cp, er*ct - et*st};
}

// Surface nodes with the total field just outside: position, n dS, n x E, n x ZH, n . E and n . ZH (times dS)
struct SurfaceSources {
  std::vector<Eigen::Vector3d> pos, ndS;
  std::vector<Eigen::Vector3cd> phase;  // exp(i k x), exp(i k y), exp(i k z) at the node
  std::vector<Eigen::Vector3cd> nxE, nxH;
  std::vector<cdouble> nE, nH;
};

SurfaceSources surface_sources(const FieldCoefficients& f, double k, cdouble m, const ShapePtr& shape, int nquad, int nphi) {
  const Geometry g = mirror_to_full_range(make_geometry(shape, nquad));
  const int N = f.nmax;
  // internal E and ZH = -i m (d M + c N) by azimuthal order on the surface
  const FieldByM E = vsh_field(k*m, f.dnm, f.cnm, N, g.r, g.theta, false);
  const FieldByM H = vsh_field(k*m, f.cnm, f.dnm, N, g.r, g.theta, false);
  const cdouble hin = -I*m, jump = m*m - 1.0;
  SurfaceSources s;
  const double dphi = 2.0*pi/nphi;
  for (Eigen::Index t = 0; t < g.theta.size(); ++t) {
    const double th = g.theta(t), st = std::sin(th), ct = std::cos(th), len = std::hypot(g.r(t), g.drdt(t));
    for (int j = 0; j < nphi; ++j) {
      const double phi = (j + 0.5)*dphi, sp = std::sin(phi), cp = std::cos(phi);
      const Eigen::Vector3d er(st*cp, st*sp, ct), et(ct*cp, ct*sp, -st);
      const Eigen::Vector3d n = (g.r(t)*er - g.drdt(t)*et)/len;
      // dS = r sqrt(r^2 + r'^2) d(cos theta) d(phi)
      const double dS = g.r(t)*len*g.wTheta(t)*dphi;
      Eigen::Vector3cd e = cartesian(E, t, th, phi);
      const Eigen::Vector3cd h = hin*cartesian(H, t, th, phi);
      // outside the surface: tangential E and all of H continuous, normal E scaled by m^2
      const cdouble en = n(0)*e(0) + n(1)*e(1) + n(2)*e(2);
      e += jump*en*n.cast<cdouble>();
      s.pos.push_back(g.r(t)*er);
      s.phase.push_back(Eigen::Vector3cd(std::polar(1.0, k*s.pos.back()(0)), std::polar(1.0, k*s.pos.back()(1)), std::polar(1.0, k*s.pos.back()(2))));
      s.ndS.push_back(n*dS);
      s.nxE.push_back(Eigen::Vector3cd(n(1)*e(2) - n(2)*e(1), n(2)*e(0) - n(0)*e(2), n(0)*e(1) - n(1)*e(0))*dS);
      s.nxH.push_back(Eigen::Vector3cd(n(1)*h(2) - n(2)*h(1), n(2)*h(0) - n(0)*h(2), n(0)*h(1) - n(1)*h(0))*dS);
      s.nE.push_back((n(0)*e(0) + n(1)*e(1) + n(2)*e(2))*dS);
      s.nH.push_back((n(0)*h(0) + n(1)*h(1) + n(2)*h(2))*dS);
    }
  }
  return s;
}

inline Eigen::Vector3cd cross3(const Eigen::Vector3cd& a, const Eigen::Vector3cd& b) {
  return {a(1)*b(2) - a(2)*b(1), a(2)*b(0) - a(0)*b(2), a(0)*b(1) - a(1)*b(0)};
}

// Plane waves along +-x, +-y, +-z with two polarizations each, combined to give chosen E and ZH at one point
struct PlaneWaveSet {
  std::array<Eigen::Vector3d, 12> khat, e;
  Eigen::Matrix<cdouble, 12, 1> c = Eigen::Matrix<cdouble, 12, 1>::Zero();
  PlaneWaveSet() {
    int j = 0;
    for (int a = 0; a < 3; ++a)
      for (double sgn : {1.0, -1.0})
        for (int b = 1; b <= 2; ++b) {
          khat[j] = sgn*Eigen::Vector3d::Unit(a);
          e[j] = Eigen::Vector3d::Unit((a + b) % 3);
          const Eigen::Vector3d hj = khat[j].cross(e[j]);
          e_axis[j] = (a + b) % 3;
          for (int q = 0; q < 3; ++q)
            if (hj(q) != 0.0) {
              h_axis[j] = q;
              h_sign[j] = hj(q);
            }
          ++j;
        }
  }
  // minimum-norm amplitudes with E and ZH = khat x E equal to E0 and H0 at p0
  void match(double k, const Eigen::Vector3d& p0, const Eigen::Vector3cd& E0, const Eigen::Vector3cd& H0) {
    Eigen::Matrix<cdouble, 6, 12> A;
    for (int j = 0; j < 12; ++j) {
      const cdouble ph = std::polar(1.0, k*khat[j].dot(p0));
      A.block<3, 1>(0, j) = e[j].cast<cdouble>()*ph;
      A.block<3, 1>(3, j) = khat[j].cross(e[j]).cast<cdouble>()*ph;
    }
    Eigen::Matrix<cdouble, 6, 1> rhs;
    rhs << E0, H0;
    c = A.completeOrthogonalDecomposition().solve(rhs);
  }
  // fields at a point given exp(i k x), exp(i k y), exp(i k z) there (k real)
  void field(const Eigen::Vector3cd& ph, Eigen::Vector3cd& E, Eigen::Vector3cd& H) const {
    E.setZero();
    H.setZero();
    for (int j = 0; j < 12; ++j) {
      const int a = j/4;
      const cdouble amp = c(j)*((j/2) % 2 == 0 ? ph(a) : std::conj(ph(a)));
      E(e_axis[j]) += amp;
      H(h_axis[j]) += h_sign[j]*amp;
    }
  }
  std::array<int, 12> e_axis{}, h_axis{};
  std::array<double, 12> h_sign{};
};

// Scattered E and ZH at p from the surface sources (Stratton and Chu 1939; Jackson 1999, Sec. 10.6); a field ref regular in the host,
// matched to the surface field nearest to p, is subtracted from the sources: its own integral vanishes outside the surface
void stratton_chu(const SurfaceSources& s, double k, const Eigen::Vector3d& p, const PlaneWaveSet* ref, Eigen::Vector3cd& E,
                  Eigen::Vector3cd& H) {
  // written in real arithmetic: complex products of std::complex are much slower in this loop
  double Er[3] = {0, 0, 0}, Ei[3] = {0, 0, 0}, Hr[3] = {0, 0, 0}, Hi[3] = {0, 0, 0};
  const double c4 = 1.0/(4.0*pi);
  for (std::size_t q = 0; q < s.pos.size(); ++q) {
    const double d[3] = {p(0) - s.pos[q](0), p(1) - s.pos[q](1), p(2) - s.pos[q](2)};
    const double R2 = d[0]*d[0] + d[1]*d[1] + d[2]*d[2], invR = 1.0/std::sqrt(R2), kR = k*R2*invR;
    const double Gr = std::cos(kR)*invR*c4, Gi = std::sin(kR)*invR*c4;
    // i k G, and g with grad' G = g (p - r')
    const double kGr = -k*Gi, kGi = k*Gr;
    const double gr = (Gr*invR + Gi*k)*invR, gi = (Gi*invR - Gr*k)*invR;
    double ar[3], ai[3], br[3], bi[3], cr, ci, dr, di;  // n x ZH, n x E, n.E, n.ZH
    for (int c = 0; c < 3; ++c) {
      ar[c] = s.nxH[q](c).real();
      ai[c] = s.nxH[q](c).imag();
      br[c] = s.nxE[q](c).real();
      bi[c] = s.nxE[q](c).imag();
    }
    cr = s.nE[q].real();
    ci = s.nE[q].imag();
    dr = s.nH[q].real();
    di = s.nH[q].imag();
    if (ref) {
      Eigen::Vector3cd er, hr;
      ref->field(s.phase[q], er, hr);
      const Eigen::Vector3d& n = s.ndS[q];
      const Eigen::Vector3cd nxe = cross3(n.cast<cdouble>(), er), nxh = cross3(n.cast<cdouble>(), hr);
      const cdouble ne = n(0)*er(0) + n(1)*er(1) + n(2)*er(2), nh = n(0)*hr(0) + n(1)*hr(1) + n(2)*hr(2);
      for (int c = 0; c < 3; ++c) {
        ar[c] -= nxh(c).real();
        ai[c] -= nxh(c).imag();
        br[c] -= nxe(c).real();
        bi[c] -= nxe(c).imag();
      }
      cr -= ne.real();
      ci -= ne.imag();
      dr -= nh.real();
      di -= nh.imag();
    }
    // E += i k G a + g (b x d + c d), H += -i k G b + g (a x d + d_H d)
    const double vr[3] = {br[1]*d[2] - br[2]*d[1] + cr*d[0], br[2]*d[0] - br[0]*d[2] + cr*d[1], br[0]*d[1] - br[1]*d[0] + cr*d[2]};
    const double vi[3] = {bi[1]*d[2] - bi[2]*d[1] + ci*d[0], bi[2]*d[0] - bi[0]*d[2] + ci*d[1], bi[0]*d[1] - bi[1]*d[0] + ci*d[2]};
    const double wr[3] = {ar[1]*d[2] - ar[2]*d[1] + dr*d[0], ar[2]*d[0] - ar[0]*d[2] + dr*d[1], ar[0]*d[1] - ar[1]*d[0] + dr*d[2]};
    const double wi[3] = {ai[1]*d[2] - ai[2]*d[1] + di*d[0], ai[2]*d[0] - ai[0]*d[2] + di*d[1], ai[0]*d[1] - ai[1]*d[0] + di*d[2]};
    for (int c = 0; c < 3; ++c) {
      Er[c] += kGr*ar[c] - kGi*ai[c] + gr*vr[c] - gi*vi[c];
      Ei[c] += kGr*ai[c] + kGi*ar[c] + gr*vi[c] + gi*vr[c];
      Hr[c] += -kGr*br[c] + kGi*bi[c] + gr*wr[c] - gi*wi[c];
      Hi[c] += -kGr*bi[c] - kGi*br[c] + gr*wi[c] + gi*wr[c];
    }
  }
  for (int c = 0; c < 3; ++c) {
    E(c) = cdouble(Er[c], Ei[c]);
    H(c) = cdouble(Hr[c], Hi[c]);
  }
}

// Nearest surface point to p: its spherical angles and distance (axisymmetric surface, so a search in theta)
void nearest_surface_point(const Shape& shape, const Eigen::Vector3d& p, double& theta0, double& phi0, double& dist) {
  const double rho = std::hypot(p(0), p(1));
  phi0 = std::atan2(p(1), p(0));
  auto d2 = [&](double t) {
    const double rr = shape.r(t), a = rr*std::sin(t) - rho, b = rr*std::cos(t) - p(2);
    return a*a + b*b;
  };
  const int M = 720;
  int best = 0;
  double dbest = d2(0.0);
  for (int i = 1; i <= M; ++i) {
    const double v = d2(pi*i/M);
    if (v < dbest) {
      dbest = v;
      best = i;
    }
  }
  // golden-section refinement in the neighbouring intervals
  double lo = pi*std::max(0, best - 1)/M, hi = pi*std::min(M, best + 1)/M;
  const double gr = 0.5*(std::sqrt(5.0) - 1.0);
  for (int it = 0; it < 60; ++it) {
    const double a = hi - gr*(hi - lo), b = lo + gr*(hi - lo);
    if (d2(a) < d2(b)) hi = b;
    else lo = a;
  }
  theta0 = 0.5*(lo + hi);
  dist = std::sqrt(d2(theta0));
}

}  // namespace

NearField near_field(const FieldCoefficients& f, const IncidentParams& inc, double k, cdouble m, const ShapePtr& shape_ptr,
                     const VectorXd& x, const VectorXd& y, const VectorXd& z, const NearFieldOptions& opts) {
  const Eigen::Index P = x.size();
  if (y.size() != P || z.size() != P) throw std::invalid_argument("near_field: x, y and z must have the same length");
  if (!shape_ptr) throw std::invalid_argument("near_field: null shape");
  const Shape& shape = *shape_ptr;
  const int N = f.nmax;
  NearField nf;
  nf.E.resize(3, P);
  nf.H.resize(3, P);
  nf.inside.assign(static_cast<std::size_t>(P), false);
  // spherical coordinates; the origin is moved slightly along z, where the regular functions are smooth
  VectorXd r(P), th(P), ph(P);
  const double r0 = 1e-6*shape.r_min();
  bool any_inside = false;
  for (Eigen::Index i = 0; i < P; ++i) {
    const double rr = std::sqrt(x(i)*x(i) + y(i)*y(i) + z(i)*z(i));
    if (!std::isfinite(rr)) throw std::invalid_argument("near_field: points must be finite");
    if (rr < r0) {
      r(i) = r0;
      th(i) = 0.0;
      ph(i) = 0.0;
    } else {
      r(i) = rr;
      th(i) = std::acos(std::clamp(z(i)/rr, -1.0, 1.0));
      ph(i) = std::atan2(y(i), x(i));
    }
    nf.inside[static_cast<std::size_t>(i)] = r(i) <= shape.r(th(i));
    any_inside = any_inside || nf.inside[static_cast<std::size_t>(i)];
  }
  if (any_inside && !f.has_internal) throw std::invalid_argument("near_field: internal field coefficients (R matrix) are required inside the particle");
  // outside points closer than r_series use the surface integral
  const double r_series = opts.r_series > 0.0 ? opts.r_series : 1.5*shape.r_max();
  std::vector<char> near(static_cast<std::size_t>(P), 0);
  bool any_near = false;
  for (Eigen::Index i = 0; i < P; ++i) {
    near[static_cast<std::size_t>(i)] = !nf.inside[static_cast<std::size_t>(i)] && r(i) < r_series;
    any_near = any_near || near[static_cast<std::size_t>(i)];
  }
  if (any_near && !f.has_internal) throw std::invalid_argument("near_field: internal field coefficients (R matrix) are required near the particle");
  SurfaceSources src;
  // about the same node spacing in theta and phi
  const int nq_s = opts.nquad > 0 ? opts.nquad : std::max(64, 3*N), nphi_s = opts.nphi > 0 ? opts.nphi : 4*nq_s;
  // a coarser copy, with three times the spacing, for points far enough from the surface
  const int nq_c = std::max(16, nq_s/3), nphi_c = std::max(32, nphi_s/3);
  SurfaceSources coarse;
  if (any_near) {
    src = surface_sources(f, k, m, shape_ptr, nq_s, nphi_s);
    coarse = surface_sources(f, k, m, shape_ptr, nq_c, nphi_c);
  }
  // within d_ref of the surface the integral subtracts a matched reference field; within d_int the field is interpolated
  // along the normal between the surface and two points where the integral is accurate
  const double spacing = shape.r_max()*std::max(pi/(2.0*nq_s), 2.0*pi/nphi_s), d_ref = 6.0*spacing, d_int = 2.0*spacing;
  const double d_coarse = 6.0*shape.r_max()*std::max(pi/(2.0*nq_c), 2.0*pi/nphi_c);
  // total field just outside the surface at theta0, phi0, with the outward normal
  auto surface_point = [&](double t0, double p0, Eigen::Vector3d& pos, Eigen::Vector3d& nrm, Eigen::Vector3cd& e, Eigen::Vector3cd& h) {
    VectorXd rr(1), tt(1);
    tt(0) = t0;
    rr(0) = shape.r(t0);
    const FieldByM Ei = vsh_field(k*m, f.dnm, f.cnm, N, rr, tt, false), Hi = vsh_field(k*m, f.cnm, f.dnm, N, rr, tt, false);
    e = cartesian(Ei, 0, t0, p0);
    h = -I*m*cartesian(Hi, 0, t0, p0);
    const double st = std::sin(t0), ct = std::cos(t0), sp = std::sin(p0), cp = std::cos(p0), dr = shape.drdt(t0);
    const Eigen::Vector3d er(st*cp, st*sp, ct), et(ct*cp, ct*sp, -st), n = (rr(0)*er - dr*et).normalized();
    e += (m*m - 1.0)*(n(0)*e(0) + n(1)*e(1) + n(2)*e(2))*n.cast<cdouble>();
    pos = rr(0)*er;
    nrm = n;
  };
  // incident plane wave: wavevector khat and E = cos(alpha) e_theta + sin(alpha) e_phi; Z H = khat x E
  const double sti = std::sin(inc.theta_inc), cti = std::cos(inc.theta_inc), spi = std::sin(inc.phi_inc), cpi = std::cos(inc.phi_inc);
  const Eigen::Vector3d khat(sti*cpi, sti*spi, cti);
  const Eigen::Vector3d e0 = std::cos(inc.alpha_pol)*Eigen::Vector3d(cti*cpi, cti*spi, -sti) +
                             std::sin(inc.alpha_pol)*Eigen::Vector3d(-spi, cpi, 0.0);
  auto incident = [&](const Eigen::Vector3d& p, Eigen::Vector3cd& e, Eigen::Vector3cd& h) {
    e = e0.cast<cdouble>()*std::polar(1.0, k*khat.dot(p));
    h = cross3(khat.cast<cdouble>(), e);
  };
  // Z H = curl E/(i k): -i (a M + b N) for E = a N + b M outside, -i m (d M + c N) inside
  const cdouble km = k*m, hin = -I*m;
  const Eigen::Index B = 64, nblocks = (P + B - 1)/B;
  std::string error;
#ifdef THEBES_HAVE_OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(thread_count())
#endif
  for (Eigen::Index b = 0; b < nblocks; ++b) {
    try {
      std::vector<Eigen::Index> in, out;
      for (Eigen::Index i = b*B; i < std::min(P, (b + 1)*B); ++i) {
        if (near[static_cast<std::size_t>(i)]) {
          Eigen::Vector3cd e, h, ei, hi;
          const Eigen::Vector3d p(x(i), y(i), z(i));
          double t0, p0, dist;
          nearest_surface_point(shape, p, t0, p0, dist);
          if (dist < d_ref) {
            Eigen::Vector3d pos, nrm;
            Eigen::Vector3cd e0s, h0s;
            surface_point(t0, p0, pos, nrm, e0s, h0s);
            PlaneWaveSet ref;
            ref.match(k, pos, e0s, h0s);
            if (dist < d_int) {
              // scattered field cubic in the distance s through s = 0, d_int, 2 d_int and 3 d_int
              const Eigen::Vector3d u = dist > 1e-12*shape.r_max() ? Eigen::Vector3d((p - pos)/dist) : nrm;
              Eigen::Vector3cd ev[3], hv[3];
              for (int j = 0; j < 3; ++j) stratton_chu(src, k, pos + (j + 1)*d_int*u, &ref, ev[j], hv[j]);
              incident(pos, ei, hi);
              const double s = dist/d_int, l0 = -(s - 1.0)*(s - 2.0)*(s - 3.0)/6.0, l1 = s*(s - 2.0)*(s - 3.0)/2.0,
                           l2 = -s*(s - 1.0)*(s - 3.0)/2.0, l3 = s*(s - 1.0)*(s - 2.0)/6.0;
              e = l0*(e0s - ei) + l1*ev[0] + l2*ev[1] + l3*ev[2];
              h = l0*(h0s - hi) + l1*hv[0] + l2*hv[1] + l3*hv[2];
            } else {
              stratton_chu(src, k, p, &ref, e, h);
            }
          } else {
            stratton_chu(dist < d_coarse ? src : coarse, k, p, nullptr, e, h);
          }
          incident(p, ei, hi);
          nf.E.col(i) = e + ei;
          nf.H.col(i) = h + hi;
        } else {
          (nf.inside[static_cast<std::size_t>(i)] ? in : out).push_back(i);
        }
      }
      for (int pass = 0; pass < 2; ++pass) {
        const auto& idx = pass == 0 ? in : out;
        if (idx.empty()) continue;
        const Eigen::Index n = static_cast<Eigen::Index>(idx.size());
        VectorXd rr(n), tt(n);
        for (Eigen::Index j = 0; j < n; ++j) {
          rr(j) = r(idx[j]);
          tt(j) = th(idx[j]);
        }
        const bool inner = pass == 0;
        const FieldByM E = inner ? vsh_field(km, f.dnm, f.cnm, N, rr, tt, false) : vsh_field(k, f.anm, f.bnm, N, rr, tt, true);
        const FieldByM H = inner ? vsh_field(km, f.cnm, f.dnm, N, rr, tt, false) : vsh_field(k, f.bnm, f.anm, N, rr, tt, true);
        for (Eigen::Index j = 0; j < n; ++j) {
          const Eigen::Index i = idx[j];
          Eigen::Vector3cd e = cartesian(E, j, tt(j), ph(i)), h = cartesian(H, j, tt(j), ph(i));
          if (inner) {
            h *= hin;
          } else {
            const Eigen::Vector3cd ei = e0.cast<cdouble>()*std::polar(1.0, k*(khat(0)*x(i) + khat(1)*y(i) + khat(2)*z(i)));
            e += ei;
            // Eigen's cross() conjugates complex vectors, hence cross3
            h = -I*h + cross3(khat.cast<cdouble>(), ei);
          }
          nf.E.col(i) = e;
          nf.H.col(i) = h;
        }
      }
    } catch (const std::exception& ex) {
#ifdef THEBES_HAVE_OPENMP
#pragma omp critical(thebes_near_field)
#endif
      error = ex.what();
    }
  }
  if (!error.empty()) throw std::runtime_error("near_field: " + error);
  return nf;
}

NearField near_field(const FieldCoefficients& f, const Incidence& inc, double k, cdouble m, const ShapePtr& shape, const VectorXd& x,
                     const VectorXd& y, const VectorXd& z, const NearFieldOptions& opts) {
  if (x.size() != y.size() || x.size() != z.size()) throw std::invalid_argument("near_field: x, y and z must have equal length");
  const Eigen::Matrix3d R = particle_axes(inc.beta, inc.alpha);
  // Points to the particle frame (rows of R^T applied to each point)
  const Eigen::Index P = x.size();
  VectorXd xp(P), yp(P), zp(P);
  for (Eigen::Index i = 0; i < P; ++i) {
    const Eigen::Vector3d q = R.transpose()*Eigen::Vector3d(x(i), y(i), z(i));
    xp(i) = q(0);
    yp(i) = q(1);
    zp(i) = q(2);
  }
  NearField nf = near_field(f, make_incident(inc, 1), k, m, shape, xp, yp, zp, opts);
  // Fields back to lab components
  const Eigen::Matrix3cd Rc = R.cast<cdouble>();
  nf.E = Rc*nf.E;
  nf.H = Rc*nf.H;
  return nf;
}

}  // namespace thebes
