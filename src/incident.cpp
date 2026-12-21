#include "thebes/incident.hpp"

#include <array>
#include <cmath>

#include "thebes/angular.hpp"

namespace thebes {

namespace {

// i^n without rounding
cdouble ipow(int n) {
  static const std::array<cdouble, 4> v{cdouble(1, 0), cdouble(0, 1), cdouble(-1, 0), cdouble(0, -1)};
  return v[static_cast<std::size_t>(((n % 4) + 4) % 4)];
}

std::vector<int> m_range(int nmax) {
  std::vector<int> v;
  for (int m = 0; m <= nmax; ++m) v.push_back(m);
  return v;
}

}  // namespace

Eigen::Matrix3d particle_axes(double beta, double alpha) {
  const double sb = std::sin(beta), cb = std::cos(beta), sa = std::sin(alpha), ca = std::cos(alpha);
  Eigen::Matrix3d R;
  // R = Rz(alpha) Ry(beta)
  R << ca*cb, -sa, ca*sb,
       sa*cb,  ca, sa*sb,
       -sb,   0.0,    cb;
  return R;
}

IncidentParams make_incident(const Incidence& inc, int nmax) {
  // In the particle frame the lab z axis is (-sin(beta), 0, cos(beta)), so theta_inc = beta and phi_inc = pi; there
  // e_theta = -(R^T x_lab rotated by psi - alpha) and e_phi = -(...), which gives alpha_pol = psi - alpha + pi
  IncidentParams p = make_incident(inc.beta, pi, inc.psi - inc.alpha + pi, nmax);
  if (std::abs(std::sin(inc.beta)) < 1e-12) p.mvalues = {1};
  return p;
}

IncidentParams make_incident(double theta_inc, double phi_inc, double alpha_pol, int nmax) {
  IncidentParams p;
  p.theta_inc = theta_inc;
  p.phi_inc = phi_inc;
  p.alpha_pol = alpha_pol;
  p.mvalues = m_range(nmax);
  return p;
}

IncidentCoefficients incident_coefficients(int nmax, const IncidentParams& inc) {
  // Mishchenko et al. (2002), Eqs. C.57-C.58 with E0 = 1 and E = cos(alpha) e_theta + sin(alpha) e_phi
  ArrayXd th(1);
  th(0) = inc.theta_inc;
  const PiTau ang = pi_tau(nmax, th);
  const double et = std::cos(inc.alpha_pol), ep = std::sin(inc.alpha_pol);
  IncidentCoefficients c;
  c.ainc.resize(p_count(nmax));
  c.binc.resize(p_count(nmax));
  for (int n = 1; n <= nmax; ++n) {
    const cdouble dn = ipow(n)*std::sqrt(4.0*pi*(2.0*n + 1.0)/(n*(n + 1.0)));
    for (int m = -n; m <= n; ++m) {
      const int p = p_index(n, m);
      const cdouble f = (m % 2 ? 1.0 : -1.0)*dn*std::exp(cdouble(0.0, -m*inc.phi_inc));
      const double pim = ang.Pi(0, p), tau = ang.Tau(0, p);
      c.binc(p) = f*(I*et*pim + ep*tau);
      c.ainc(p) = f*(I*et*tau + ep*pim);
    }
  }
  return c;
}

}  // namespace thebes
