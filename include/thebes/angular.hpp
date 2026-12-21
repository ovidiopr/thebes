#pragma once

#include <cmath>
#include <stdexcept>
#include <vector>

#include "thebes/types.hpp"

namespace thebes {

// Linear p-index (0-based) for 1 <= n, |m| <= n: p = n(n+1) + m - 1
inline int p_index(int n, int m) { return n*(n + 1) + m - 1; }

// Number of (n, m) pairs for n = 1..nmax
inline int p_count(int nmax) { return nmax*(nmax + 2); }

// Angular functions pi_nm, tau_nm (Mishchenko 2002, p. 373) and d_n0 = P_n(cos theta)
template <typename Real>
struct PiTauT {
  Eigen::Array<Real, Eigen::Dynamic, Eigen::Dynamic> Pi;   // [T x P] pi_nm, columns p_index(n, m)
  Eigen::Array<Real, Eigen::Dynamic, Eigen::Dynamic> Tau;  // [T x P] tau_nm
  Eigen::Array<Real, Eigen::Dynamic, Eigen::Dynamic> P0;    // [T x nmax] P_n(cos theta), column n-1
};
using PiTau = PiTauT<double>;

// pi_nm = m d^n_0m/sin(theta) and tau_nm = d(d^n_0m)/dtheta (Mishchenko et al. 2002, App. B); for m = 0, tau_n0 = dP_n/dtheta
template <typename Real>
PiTauT<Real> pi_tau(int nmax, const Eigen::Array<Real, Eigen::Dynamic, 1>& theta) {
  using std::cos;
  using std::sin;
  using std::sqrt;
  if (nmax < 1) throw std::invalid_argument("pi_tau: nmax must be >= 1");
  const Eigen::Index T = theta.size();
  PiTauT<Real> out;
  out.Pi.setZero(T, p_count(nmax));
  out.Tau.setZero(T, p_count(nmax));
  out.P0.setZero(T, nmax);
  std::vector<Real> pv(static_cast<std::size_t>(nmax) + 1);
  for (Eigen::Index t = 0; t < T; ++t) {
    const Real c = cos(theta(t)), s = sin(theta(t));
    // m = 0: Bonnet's recurrence for P_n and its theta derivative
    Real p0 = 1, p1 = c, d0 = 0, d1 = -s;
    out.P0(t, 0) = p1;
    out.Tau(t, p_index(1, 0)) = d1;
    for (int n = 2; n <= nmax; ++n) {
      const Real p2 = (Real(2*n - 1)*c*p1 - Real(n - 1)*p0)/Real(n);
      const Real d2 = (Real(2*n - 1)*(c*d1 - s*p1) - Real(n - 1)*d0)/Real(n);
      p0 = p1; p1 = p2; d0 = d1; d1 = d2;
      out.P0(t, n - 1) = p1;
      out.Tau(t, p_index(n, 0)) = d1;
    }
    // m >= 1: pi obeys the recurrence of d^n_0m in n, starting from pi_mm = m sqrt((2m)!)/(2^m m!) sin^(m-1)
    Real start = 1;
    for (int m = 1; m <= nmax; ++m) {
      start *= sqrt(Real(2*m - 1)/Real(2*m))*(m > 1 ? s : Real(1));
      pv[m - 1] = 0;
      pv[m] = Real(m)*start;
      for (int n = m + 1; n <= nmax; ++n)
        pv[n] = (Real(2*n - 1)*c*pv[n - 1] - sqrt(Real((n - 1)*(n - 1) - m*m))*pv[n - 2])/sqrt(Real(n*n - m*m));
      const Real spi = m % 2 ? Real(1) : Real(-1);
      for (int n = m; n <= nmax; ++n) {
        const Real tau = (Real(n)*c*pv[n] - sqrt(Real(n*n - m*m))*pv[n - 1])/Real(m);
        out.Pi(t, p_index(n, m)) = pv[n];
        out.Tau(t, p_index(n, m)) = tau;
        out.Pi(t, p_index(n, -m)) = spi*pv[n];
        out.Tau(t, p_index(n, -m)) = -spi*tau;
      }
    }
  }
  return out;
}

// Double-precision convenience overload
inline PiTau pi_tau(int nmax, const ArrayXd& theta) { return pi_tau<double>(nmax, theta); }

}  // namespace thebes
