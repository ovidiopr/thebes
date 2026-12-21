#include "thebes/orientation.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "thebes/field_coeffs.hpp"
#include "thebes/incident.hpp"
#include "thebes/quadrature.hpp"

namespace thebes {

namespace {

using Vec3 = std::array<double, 3>;

// Hermitian 2x2 matrices for extinction and scattering in the lab (x, y) polarization basis
struct PolarizationMatrices {
  Eigen::Matrix2cd ext = Eigen::Matrix2cd::Zero();
  Eigen::Matrix2cd sca = Eigen::Matrix2cd::Zero();
};

// Particle frame of particle_axes(beta, alpha): the beam has theta_p = beta, phi_p = pi, and a lab field (Ex, Ey) has
// (E_theta, E_phi) = R (Ex, Ey) with R = -[[cos(alpha), sin(alpha)], [-sin(alpha), cos(alpha)]] (as in make_incident(Incidence))
PolarizationMatrices axis_matrices(double k, int nmax, const TRList& tr, double beta, double alpha) {
  const double sa = std::sin(alpha), ca = std::cos(alpha);
  // J_(theta,phi) = R J_(x,y)
  Eigen::Matrix2d R;
  R << -ca, -sa, sa, -ca;
  // Incident E along e_theta (alpha_p = 0) and along e_phi (alpha_p = pi/2)
  IncidentParams i0 = make_incident(beta, pi, 0.0, nmax), i1 = make_incident(beta, pi, pi/2, nmax);
  if (std::abs(std::sin(beta)) < 1e-12) i0.mvalues = i1.mvalues = {1};
  const FieldCoefficients f[2] = {field_coefficients(nmax, tr, i0), field_coefficients(nmax, tr, i1)};
  Eigen::Matrix2cd A, S;
  for (int i = 0; i < 2; ++i)
    for (int j = 0; j < 2; ++j) {
      // Eigen dot conjugates its first argument; scattered anm, bnm and incident ainc, binc as in fixed_cross_sections
      A(i, j) = f[i].anm.dot(f[j].ainc) + f[i].bnm.dot(f[j].binc);
      S(i, j) = f[i].anm.dot(f[j].anm) + f[i].bnm.dot(f[j].bnm);
    }
  const double k2 = k*k;
  // Cext = -Re(J^H A J)/k^2 and Csca = J^H S J/k^2 in the (theta, phi) basis
  const Eigen::Matrix2cd Mext = -(A + A.adjoint())/(2.0*k2);
  const Eigen::Matrix2cd Msca = S/k2;
  const Eigen::Matrix2cd Rc = R.cast<cdouble>();
  PolarizationMatrices m;
  m.ext = Rc.transpose()*Mext*Rc;
  m.sca = Rc.transpose()*Msca*Rc;
  return m;
}

// C = Tr(M rho) = K0 + K1 q + K2 u + K3 v
std::array<double, 4> stokes_row(const Eigen::Matrix2cd& M) {
  return {0.5*(M(0, 0) + M(1, 1)).real(), 0.5*(M(0, 0) - M(1, 1)).real(), M(0, 1).real(), -M(0, 1).imag()};
}

}  // namespace

std::vector<AxisSample> orientation_samples(const Orientation& o) {
  if (!(o.spread > 0.0)) return {AxisSample{o.beta, o.alpha, 1.0}};
  if (o.n_gamma < 1 || o.n_psi < 1) throw std::invalid_argument("orientation_samples: n_gamma and n_psi must be positive");
  const double kappa = 1.0/(o.spread*o.spread);
  // The density exp(kappa (cos gamma - 1)) is negligible beyond 6 spreads
  const double gmax = std::min(pi, 6.0*o.spread);
  const GaussLegendre gl = gauss_legendre(o.n_gamma, 0.0, gmax);
  const double sb = std::sin(o.beta), cb = std::cos(o.beta), sa = std::sin(o.alpha), ca = std::cos(o.alpha);
  const Vec3 n0{sb*ca, sb*sa, cb};
  const Vec3 u{cb*ca, cb*sa, -sb};
  const Vec3 v{-sa, ca, 0.0};
  std::vector<AxisSample> out;
  out.reserve(static_cast<std::size_t>(o.n_gamma)*o.n_psi);
  double total = 0.0;
  for (int i = 0; i < o.n_gamma; ++i) {
    const double g = gl.x(i);
    const double wg = gl.w(i)*std::exp(kappa*(std::cos(g) - 1.0))*std::sin(g);
    for (int j = 0; j < o.n_psi; ++j) {
      const double psi = 2.0*pi*j/o.n_psi;
      Vec3 n;
      for (int c = 0; c < 3; ++c) n[c] = std::cos(g)*n0[c] + std::sin(g)*(std::cos(psi)*u[c] + std::sin(psi)*v[c]);
      AxisSample s;
      s.beta = std::acos(std::max(-1.0, std::min(1.0, n[2])));
      s.alpha = std::atan2(n[1], n[0]);
      s.weight = wg/o.n_psi;
      total += s.weight;
      out.push_back(s);
    }
  }
  if (!(total > 0.0)) throw std::runtime_error("orientation_samples: the orientation distribution has no weight");
  for (auto& s : out) s.weight /= total;
  return out;
}

OrientedCrossSections oriented_cross_sections(double k, int nmax, const TRList& tr, const Orientation& o, const Stokes& st, double r_v) {
  if (!(st.I > 0.0)) throw std::invalid_argument("oriented_cross_sections: the Stokes intensity I must be positive");
  if (st.Q*st.Q + st.U*st.U + st.V*st.V > st.I*st.I*(1.0 + 1e-12))
    throw std::invalid_argument("oriented_cross_sections: the Stokes vector must satisfy Q^2 + U^2 + V^2 <= I^2");
  PolarizationMatrices acc;
  for (const AxisSample& s : orientation_samples(o)) {
    const PolarizationMatrices m = axis_matrices(k, nmax, tr, s.beta, s.alpha);
    acc.ext += s.weight*m.ext;
    acc.sca += s.weight*m.sca;
  }
  OrientedCrossSections r;
  r.Kext = stokes_row(acc.ext);
  r.Ksca = stokes_row(acc.sca);
  for (int i = 0; i < 4; ++i) r.Kabs[i] = r.Kext[i] - r.Ksca[i];
  const double q = st.Q/st.I, u = st.U/st.I, v = st.V/st.I;
  r.c.Cext = r.Kext[0] + r.Kext[1]*q + r.Kext[2]*u + r.Kext[3]*v;
  r.c.Csca = r.Ksca[0] + r.Ksca[1]*q + r.Ksca[2]*u + r.Ksca[3]*v;
  r.c.Cabs = r.c.Cext - r.c.Csca;
  set_efficiencies(r.c, r_v);
  return r;
}

}  // namespace thebes
