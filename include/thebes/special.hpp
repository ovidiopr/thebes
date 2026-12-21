#pragma once

// Riccati-Bessel functions; scalar algorithms adapted from scattnlay (O. Pena-Rodriguez, K. Ladutenko), src/special-functions-impl.hpp
// Changes from scattnlay: psi_n = psi_{n-1}/(D1_n + n/z) and psi_0*zeta_0 = -i exp(iz) sin(z) avoid cancellation for small |z|
// Changes from scattnlay: cot, sin and cos use expm1, sinh and cosh to keep Im parts accurate for nearly real z

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <stdexcept>
#include <vector>

#include "thebes/types.hpp"

namespace thebes {
namespace special {

// Number of significant digits lost in forward recurrence (Kapteyn inequality)
template <typename Real>
Real kapteyn_lost_digits(int n, const std::complex<Real>& z) {
  using std::log;
  using std::sqrt;
  using std::abs;
  using std::floor;
  const std::complex<Real> one(1);
  const std::complex<Real> zn = z/Real(n);
  const std::complex<Real> s = sqrt(one - zn*zn);
  const std::complex<Real> term = log(zn) + s - log(one + s);
  return floor((abs(z.imag()) - log(Real(2)) - Real(n)*term.real())/log(Real(10)) + Real(0.5));
}

// Starting order for the downward recurrence of D1
template <typename Real>
int n_star(int nmax, const std::complex<Real>& z, int valid_digits = 16) {
  using std::abs;
  using std::ceil;
  using std::pow;
  if (nmax == 0) nmax = 1;
  const Real forward_loss = kapteyn_lost_digits(nmax, z);
  const Real absz = abs(z);
  const int increment = static_cast<int>(ceil(std::max(Real(15)*pow(absz, Real(1)/Real(3)), Real(5))));
  int nstar = std::max(nmax, static_cast<int>(ceil(absz))) + increment;
  for (int iter = 0; iter < 100; ++iter) {
    if (kapteyn_lost_digits(nstar, z) - forward_loss > Real(valid_digits)) break;
    nstar += increment;
  }
  return nstar;
}

// cot(z) = (4 t e + i s (e - 1)(1 + e)(1 + t^2))/((e - 1)^2 + t^2 (1 + e)^2), t = tan(Re z), e = exp(-2 s Im z), s = sign(Im z)
template <typename Real>
std::complex<Real> complex_cot(const std::complex<Real>& z) {
  using std::exp;
  using std::expm1;
  using std::tan;
  const Real sgn = (z.imag() > Real(0)) ? Real(1) : Real(-1);
  const Real em1 = expm1(Real(-2)*sgn*z.imag());
  const Real e = exp(Real(-2)*sgn*z.imag());
  const Real t = tan(z.real());
  const Real onepe = Real(1) + e;
  const Real den = em1*em1 + t*t*onepe*onepe;
  return {Real(4)*t*e/den, sgn*em1*onepe*(Real(1) + t*t)/den};
}

// Complex sine with accurate imaginary part for nearly real z
template <typename Real>
std::complex<Real> complex_sin(const std::complex<Real>& z) {
  using std::cos;
  using std::cosh;
  using std::sin;
  using std::sinh;
  return {sin(z.real())*cosh(z.imag()), cos(z.real())*sinh(z.imag())};
}

// Complex cosine with accurate imaginary part for nearly real z
template <typename Real>
std::complex<Real> complex_cos(const std::complex<Real>& z) {
  using std::cos;
  using std::cosh;
  using std::sin;
  using std::sinh;
  return {cos(z.real())*cosh(z.imag()), -sin(z.real())*sinh(z.imag())};
}

// Logarithmic derivative D1_n = psi_n'/psi_n for n = 0..nmax by downward recurrence
template <typename Real>
std::vector<std::complex<Real>> downward_d1(const std::complex<Real>& z, int nmax, int valid_digits = 16) {
  using C = std::complex<Real>;
  const int nstar = n_star(nmax, z, valid_digits);
  std::vector<C> d1(static_cast<std::size_t>(nstar) + 1, C(0));
  const C zinv = C(1)/z;
  for (int n = nstar; n > 0; --n) {
    const C nz = Real(n)*zinv;
    d1[n - 1] = nz - C(1)/(d1[n] + nz);
  }
  d1[0] = complex_cot(z);
  d1.resize(static_cast<std::size_t>(nmax) + 1);
  return d1;
}

// Upward factor psi_n/psi_{n-1}: a = n/z - D1_{n-1} and 1/b with b = D1_n + n/z are equal; the larger form has no cancellation
template <typename Real>
std::complex<Real> upward_factor(const std::complex<Real>& a, const std::complex<Real>& b) {
  return std::norm(a) >= std::norm(b) ? a : std::complex<Real>(1)/b;
}

// Riccati-Bessel functions psi_n = z j_n(z), zeta_n = z h1_n(z) and their logarithmic derivatives
template <typename Real>
struct RiccatiBessel {
  std::vector<std::complex<Real>> psi;
  std::vector<std::complex<Real>> zeta;
  std::vector<std::complex<Real>> d1;
  std::vector<std::complex<Real>> d3;
};

// Evaluates psi_n, zeta_n, D1_n, D3_n for n = 0..nmax (zeta and D3 only if with_zeta)
template <typename Real>
RiccatiBessel<Real> riccati_bessel(const std::complex<Real>& z, int nmax, bool with_zeta = true) {
  using C = std::complex<Real>;
  using std::cos;
  using std::exp;
  using std::sin;
  if (nmax < 0) throw std::invalid_argument("riccati_bessel: nmax must be >= 0");
  RiccatiBessel<Real> rb;
  const std::size_t sz = static_cast<std::size_t>(nmax) + 1;
  if (z == C(0)) {
    rb.psi.assign(sz, C(0));
    rb.d1.assign(sz, C(std::numeric_limits<Real>::infinity()));
    if (with_zeta) {
      rb.zeta.assign(sz, C(0, -std::numeric_limits<Real>::infinity()));
      rb.d3.assign(sz, C(-std::numeric_limits<Real>::infinity()));
    }
    return rb;
  }
  rb.d1 = downward_d1(z, nmax);
  const C zinv = C(1)/z;
  const C s0 = complex_sin(z);
  rb.psi.resize(sz);
  rb.psi[0] = s0;
  for (int n = 1; n <= nmax; ++n) rb.psi[n] = rb.psi[n - 1]*upward_factor(Real(n)*zinv - rb.d1[n - 1], rb.d1[n] + Real(n)*zinv);
  if (!with_zeta) return rb;
  std::vector<C> psizeta(sz);
  rb.d3.resize(sz);
  rb.zeta.resize(sz);
  psizeta[0] = s0*C(0, -1)*C(cos(z.real()), sin(z.real()))*exp(-z.imag());
  rb.d3[0] = C(0, 1);
  for (int n = 1; n <= nmax; ++n) {
    psizeta[n] = psizeta[n - 1]*(Real(n)*zinv - rb.d3[n - 1])*upward_factor(Real(n)*zinv - rb.d1[n - 1], rb.d1[n] + Real(n)*zinv);
    rb.d3[n] = rb.d1[n] + C(0, 1)/psizeta[n];
  }
  for (std::size_t n = 0; n < sz; ++n) rb.zeta[n] = psizeta[n]/rb.psi[n];
  return rb;
}

}  // namespace special

// psi_n(x) = x j_n(x) for real x; returns [X x (nmax+1)], column n
inline ArrayXXd rb_psi(const ArrayXd& x, int nmax) {
  ArrayXXd out(x.size(), nmax + 1);
  for (Eigen::Index i = 0; i < x.size(); ++i) {
    const auto rb = special::riccati_bessel<double>(cdouble(x(i), 0.0), nmax, false);
    for (int n = 0; n <= nmax; ++n) out(i, n) = rb.psi[n].real();
  }
  return out;
}

// psi_n(z) = z j_n(z) for complex z; returns [Z x (nmax+1)], column n
inline ArrayXXcd rb_psi(const ArrayXcd& z, int nmax) {
  ArrayXXcd out(z.size(), nmax + 1);
  for (Eigen::Index i = 0; i < z.size(); ++i) {
    const auto rb = special::riccati_bessel<double>(z(i), nmax, false);
    for (int n = 0; n <= nmax; ++n) out(i, n) = rb.psi[n];
  }
  return out;
}

// chi_n(x) = x y_n(x) for real x; returns [X x (nmax+1)]
inline ArrayXXd rb_chi(const ArrayXd& x, int nmax) {
  ArrayXXd out(x.size(), nmax + 1);
  for (Eigen::Index i = 0; i < x.size(); ++i) {
    const auto rb = special::riccati_bessel<double>(cdouble(x(i), 0.0), nmax, true);
    for (int n = 0; n <= nmax; ++n) out(i, n) = rb.zeta[n].imag();
  }
  return out;
}

// zeta_n(z) = z h1_n(z) = psi_n + i chi_n; returns [Z x (nmax+1)]
inline ArrayXXcd rb_zeta(const ArrayXcd& z, int nmax) {
  ArrayXXcd out(z.size(), nmax + 1);
  for (Eigen::Index i = 0; i < z.size(); ++i) {
    const auto rb = special::riccati_bessel<double>(z(i), nmax, true);
    for (int n = 0; n <= nmax; ++n) out(i, n) = rb.zeta[n];
  }
  return out;
}

}  // namespace thebes
