#include "thebes/bessel_products.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

#include "thebes/special.hpp"

namespace thebes {

namespace {

// u_{rb} = 2^b d^b/dX^b [X^(n-1/2) (1-1/X)^r] at X = 1 by its recurrence in b; u[b][r], b = 0..bmax
std::vector<std::vector<double>> u_table(int n, int bmax) {
  std::vector<std::vector<double>> u(bmax + 1, std::vector<double>(bmax + 2, 0.0));
  u[0][0] = 1.0;
  for (int b = 0; b < bmax; ++b)
    for (int r = 0; r <= b + 1; ++r)
      u[b + 1][r] = (2.0*n - 1.0 - 4.0*r)*u[b][r] - (2.0*n - 1.0 - 2.0*r)*u[b][r + 1] + (r > 0 ? 2.0*r*u[b][r - 1] : 0.0);
  return u;
}

}  // namespace

std::vector<cdouble> fplus_row(int n, cdouble m, double x) {
  // F+_{nk}(x) for k = n-4, n-6, ... >= 0 (entry k): series of Appendix B of Somerville et al., JQSRT 123, 153 (2013)
  std::vector<cdouble> F(n > 3 ? n - 3 : 0, 0.0);
  if (n < 4) return F;
  const double eps = std::numeric_limits<double>::epsilon();
  const cdouble t = (m - 1.0)*(m + 1.0);
  const auto u = u_table(n, n/2);
  const bool test1 = std::abs(m) >= 2.0;  // for |m| < 2 the finite first sum is added without a stopping test
  double alpha0 = 1.0;                     // constant term of x^(2q+k-n+2)/(2^q q!) at q = qmin, with sign
  for (int k = n - 4; k >= 0; k -= 2) {
    const int qmin = (n - k)/2 - 1, qint = n - k;
    alpha0 = -alpha0/(n - k - 2);
    cdouble sum = 0.0, alpha = alpha0;
    int quiet = 0;
    // add terms until three in a row are below eps |sum|
    auto add = [&](cdouble term) {
      if (!std::isfinite(term.real()) || !std::isfinite(term.imag()))
        throw std::runtime_error("Bessel products overflow at x = " + std::to_string(x) +
                                 ": size too large for the spheroid algorithm in double precision");
      const bool small = std::abs(term) <= eps*std::abs(sum);
      if (!small) sum += term;
      quiet = small ? quiet + 1 : 0;
      return quiet >= 3;
    };
    bool done = false;
    // q < n - k: g_q = sum_j beta_jq u_{q-j, n-k-q-1}, beta_jq = C(q, j) (m^2 - 1)^j
    for (int q = qmin; q < qint && !done; ++q) {
      const int b = n - k - q - 1;
      cdouble g = 0.0, beta = 1.0;
      for (int j = 0; j <= q; ++j) {
        if (j > 0) beta *= double(q - j + 1)/j*t;
        if (j >= std::max(0, 2*q + k - n + 1)) g += beta*u[b][q - j];
      }
      if (test1) {
        done = add(alpha*g);
      } else {
        sum += alpha*g;
        if (!std::isfinite(std::abs(sum))) add(sum);
      }
      alpha *= -x*x/(2.0*(q + 1));
    }
    // q >= n - k, always tested: g_q = sum_i c_iq with c_qq = 1/(2k+1) at q = n - k and c_{i-1,q} from c_{iq}
    cdouble cqq = 1.0/(2.0*k + 1.0);
    quiet = 0;
    done = false;
    for (int q = qint; !done; ++q) {
      cdouble c = cqq, g = cqq;
      for (int i = q - 1; i >= 0; --i) {
        c *= m*m*double((i + 1)*(2*i + 1 - 2*n))/double(q - i)/double(2*k + 2*q - 2*i + 1);
        g += c;
      }
      done = add(alpha*g);
      alpha *= -x*x/(2.0*(q + 1));
      cqq /= double(2*q + 1 - 2*n);
      if (q > qint + 100000) throw std::runtime_error("fplus_row: series did not converge");
    }
    // chi_n = -w_n in the Riccati-Bessel convention used here
    F[k] = -std::pow(m, k + 1)*sum;
  }
  return F;
}

Tensor3cd fplus_over_x(int nmax, cdouble m, const ArrayXd& x, ArrayXXd* chi_out, ArrayXXcd* psi_out) {
  const Eigen::Index X = x.size();
  const ArrayXXcd psi = rb_psi(ArrayXcd(m*x.cast<cdouble>()), nmax);  // psi_k(mx), [X x N+1]
  const ArrayXXd chi = rb_chi(x, nmax);                                  // chi_n(x), [X x N+1]
  Tensor3cd F(nmax + 1, nmax + 1, X, cdouble(0.0));
  for (Eigen::Index i = 0; i < X; ++i) {
    // top row n = nmax from the series; near-diagonal band k >= n - 2 without cancellations, directly
    const std::vector<cdouble> top = fplus_row(nmax, m, x(i));
    for (std::size_t k = 0; k < top.size(); ++k) F(nmax, static_cast<Eigen::Index>(k), i) = top[k]/x(i);
    for (int k = 0; k <= nmax; ++k)
      for (int n = k % 2; n <= std::min(k + 2, nmax); n += 2) F(n, k, i) = chi(i, n)*psi(i, k);
    // remaining entries from Eq. 51 solved for F+_{n,k-1}, sweeping k downwards
    for (int k = nmax; k >= 1; --k)
      for (int n = k + 3; n < nmax; n += 2)
        F(n, k - 1, i) = (F(n + 1, k, i) + F(n - 1, k, i))*(2.0*k + 1.0)/((2.0*n + 1.0)*m) - F(n, k + 1, i);
  }
  if (chi_out) *chi_out = chi;
  if (psi_out) *psi_out = psi;
  return F;
}

namespace {

// Products with derivatives from G = F/x by Eqs. 59-62 (G is [N+2 x N+2 x X], n + k even); outputs are [X x N x N]
void with_derivatives(const Tensor3cd& G, BesselProducts& out) {
  const int N = static_cast<int>(G.dim1()) - 2;
  const Eigen::Index X = G.dim3();
  for (Tensor3cd* t : {&out.zetapsi, &out.zetaprimepsi, &out.zetapsiprime, &out.zetaprimepsiprime_nn, &out.zetaprimepsiprime_kk})
    *t = Tensor3cd(X, N, N);
  for (Eigen::Index i = 0; i < X; ++i)
    for (int n = 1; n <= N; ++n)
      for (int k = 1; k <= N; ++k) {
        const double dn = 2.0*n + 1.0, dk = 2.0*k + 1.0;
        if ((n + k) % 2) {
          out.zetaprimepsi(i, n - 1, k - 1) = ((n + 1.0)*G(n - 1, k, i) - double(n)*G(n + 1, k, i))/dn;
          out.zetapsiprime(i, n - 1, k - 1) = ((k + 1.0)*G(n, k - 1, i) - double(k)*G(n, k + 1, i))/dk;
          continue;
        }
        out.zetapsi(i, n - 1, k - 1) = G(n, k, i);
        const cdouble mm = G(n - 1, k - 1, i), mp = G(n - 1, k + 1, i), pm = G(n + 1, k - 1, i), pp = G(n + 1, k + 1, i);
        const double nk = n + k + 1.0;
        out.zetaprimepsiprime_kk(i, n - 1, k - 1) = (nk*((k + 1.0)*mm + double(k)*pp) + double(k - n)*((k + 1.0)*pm + double(k)*mp))/(dn*dk);
        out.zetaprimepsiprime_nn(i, n - 1, k - 1) = (nk*((n + 1.0)*mm + double(n)*pp) + double(n - k)*((n + 1.0)*mp + double(n)*pm))/(dn*dk);
      }
}

}  // namespace

void modified_bessel_products(int nmax, cdouble m, const ArrayXd& x, int nb, BesselProductMode mode, BesselProducts& xp,
                              BesselProducts& pp) {
  const Eigen::Index X = x.size();
  const int N2 = nmax + 2;
  ArrayXXd chi;
  ArrayXXcd psik;
  Tensor3cd chipsi;
  if (mode == BesselProductMode::Spheroid) {
    // F+/x: for spheroids the dropped terms integrate to zero (Sec. 4)
    chipsi = fplus_over_x(std::max(nb, nmax) + 1, m, x, &chi, &psik);
  } else {
    psik = rb_psi(ArrayXcd(m*x.cast<cdouble>()), nmax + 1);
    chi = rb_chi(x, nmax + 1);
    chipsi = Tensor3cd(N2, N2, X);
    for (Eigen::Index i = 0; i < X; ++i)
      for (int k = 0; k < N2; ++k)
        for (int n = k % 2; n < N2; n += 2) chipsi(n, k, i) = chi(i, n)*psik(i, k);
  }
  // zeta = psi + i chi for Q and psi alone for P, both over n, k <= N + 1
  const ArrayXXd psin = rb_psi(x, nmax + 1);
  Tensor3cd Gx(N2, N2, X), Gp(N2, N2, X);
  for (Eigen::Index i = 0; i < X; ++i)
    for (int k = 0; k < N2; ++k)
      for (int n = k % 2; n < N2; n += 2) {
        Gp(n, k, i) = psin(i, n)*psik(i, k);
        Gx(n, k, i) = Gp(n, k, i) + I*chipsi(n, k, i);
      }
  with_derivatives(Gx, xp);
  with_derivatives(Gp, pp);
  // diagonal integrands of Eqs. 25-27 rewritten with Eq. 65 to avoid cancellations
  const cdouble m2m1om = (m - 1.0)*(m + 1.0)/m;
  for (BesselProducts* b : {&xp, &pp}) b->diag_L1.resize(X, nmax), b->diag_L2.resize(X, nmax), b->diag_L3.resize(X, nmax);
  for (Eigen::Index i = 0; i < X; ++i)
    for (int n = 1; n <= nmax; ++n) {
      for (int w = 0; w < 2; ++w) {
        // w = 0: zeta_n(x) for Q, w = 1: psi_n(x) for P
        const cdouble zn = psin(i, n) + (w ? 0.0 : I*chi(i, n)), zn1 = psin(i, n + 1) + (w ? 0.0 : I*chi(i, n + 1));
        BesselProducts& b = w ? pp : xp;
        b.diag_L1(i, n - 1) = m*zn*psik(i, n + 1) - zn1*psik(i, n);
        b.diag_L2(i, n - 1) = zn*psik(i, n + 1) - m*zn1*psik(i, n) + m2m1om*((n + 1.0)/x(i))*zn*psik(i, n);
        b.diag_L3(i, n - 1) = zn*psik(i, n)/(m*x(i)*x(i));
      }
    }
}

}  // namespace thebes
