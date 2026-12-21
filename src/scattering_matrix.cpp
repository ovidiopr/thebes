#include "thebes/scattering_matrix.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "thebes/parallel.hpp"

namespace thebes {

namespace {

// CG(a alpha b beta | J, alpha + beta) into out[J - Jmin]; scratch buffers are reused between calls
int cg_into(int a, int alpha, int b, int beta, std::vector<double>& out) {
  // Schulten-Gordon recurrence in J for the 3j symbol (J a b; -g alpha beta), run from both ends and matched in the middle
  thread_local std::vector<double> Av, f;
  const int g = alpha + beta;
  const int Jmin = std::max(std::abs(a - b), std::abs(g)), Jmax = a + b;
  out.clear();
  if (std::abs(alpha) > a || std::abs(beta) > b || Jmin > Jmax) return Jmin;
  const int L = Jmax - Jmin + 1;
  Av.assign(static_cast<std::size_t>(L) + 1, 0.0);
  for (int J = Jmin; J <= Jmax; ++J)
    Av[J - Jmin] = std::sqrt((double(J)*J - (a - b)*(a - b))*((a + b + 1.0)*(a + b + 1.0) - double(J)*J)*(double(J)*J - double(g)*g));
  auto A = [&](int J) { return Av[J - Jmin]; };
  const double ab = a*(a + 1.0) - b*(b + 1.0);
  auto B = [&](int J) { return (2.0*J + 1.0)*(g*ab + J*(J + 1.0)*(beta - alpha)); };
  std::vector<double>& h = out;
  h.assign(L, 0.0);
  // downward from Jmax
  h[L - 1] = 1.0;
  if (L > 1) h[L - 2] = -B(Jmax)/((Jmax + 1.0)*A(Jmax));
  for (int J = Jmax - 1; J > Jmin; --J) {
    const int i = J - Jmin;
    h[i - 1] = -(J*A(J + 1)*h[i + 1] + B(J)*h[i])/((J + 1.0)*A(J));
  }
  if (Jmin > 0 && L > 2) {
    // upward from Jmin to the middle, then rescaled onto the downward values
    const int top = L/2;
    f.assign(static_cast<std::size_t>(top) + 1, 0.0);
    f[0] = 1.0;
    f[1] = -B(Jmin)/(Jmin*A(Jmin + 1));
    for (int i = 1; i < top; ++i) {
      const int J = Jmin + i;
      f[i + 1] = -(B(J)*f[i] + (J + 1.0)*A(J)*f[i - 1])/(J*A(J + 1));
    }
    const int k = std::abs(f[top - 1]) > std::abs(f[top]) ? top - 1 : top;
    const double scale = h[k]/f[k];
    for (int i = 0; i <= k; ++i) h[i] = f[i]*scale;
  }
  // CG = sign sqrt(2J+1) 3j, normalized by sum over J of CG^2 = 1 with CG(J = a + b) > 0
  double norm = 0.0;
  for (int i = 0; i < L; ++i) {
    h[i] *= std::sqrt(2.0*(Jmin + i) + 1.0);
    norm += h[i]*h[i];
  }
  const double s = (h[L - 1] > 0 ? 1.0 : -1.0)/std::sqrt(norm);
  for (double& v : h) v *= s;
  return Jmin;
}

}  // namespace

std::vector<double> clebsch_gordan(int a, int alpha, int b, int beta, int& Jmin) {
  std::vector<double> out;
  Jmin = cg_into(a, alpha, b, beta, out);
  return out;
}

namespace {

double parity(int k) { return k % 2 ? -1.0 : 1.0; }

cdouble ipow(int k) {
  static const cdouble v[4] = {cdouble(1, 0), cdouble(0, 1), cdouble(-1, 0), cdouble(0, -1)};
  return v[((k % 4) + 4) % 4];
}

// Wigner d^l_{mn}(theta) for l = 0..lmax from its three-term recurrence in l (zero below max(|m|, |n|))
VectorXd wigner_d(int m, int n, int lmax, double x, double d0) {
  VectorXd d = VectorXd::Zero(lmax + 1);
  const int l0 = std::max(std::abs(m), std::abs(n));
  if (l0 > lmax) return d;
  d(l0) = d0;
  for (int l = l0; l < lmax; ++l) {
    const double a = std::sqrt((double(l + 1)*(l + 1) - m*m)*(double(l + 1)*(l + 1) - n*n));
    if (l == 0) {
      d(1) = x*d(0);
      continue;
    }
    const double b = std::sqrt((double(l)*l - m*m)*(double(l)*l - n*n));
    d(l + 1) = ((2.0*l + 1.0)*(l*(l + 1.0)*x - m*n)*d(l) - (l + 1.0)*b*(l > l0 ? d(l - 1) : 0.0))/(l*a);
  }
  return d;
}

}  // namespace

ScatteringMatrix scattering_matrix_oa(const TRList& tr, double k, double Csca, int n_theta) {
  // expansion coefficients of Mishchenko, JOSA A 8, 871 (1991), from T in the helicity-like combinations T1, T2
  if (tr.empty()) throw std::invalid_argument("scattering_matrix_oa: empty T-matrix list");
  const int N = max_order(tr);
  for (int m = 0; m <= N; ++m)
    if (static_cast<int>(tr.size()) <= m || tr[m].m != m) throw std::invalid_argument("scattering_matrix_oa: T must hold m = 0..nmax");
  // T1, T2 for m = -N..N as [N+1 x N+1] in (n, n'), index m + N
  std::vector<MatrixXcd> T1(2*N + 1, MatrixXcd::Zero(N + 1, N + 1)), T2(2*N + 1, MatrixXcd::Zero(N + 1, N + 1));
  for (int m = 0; m <= N; ++m) {
    VectorXi nv;
    const MatrixXcd F = full_matrix(tr[m].T, &nv);
    const Eigen::Index K = nv.size();
    for (Eigen::Index i = 0; i < K; ++i)
      for (Eigen::Index j = 0; j < K; ++j) {
        const cdouble t11 = F(i, j), t12 = F(i, K + j), t21 = F(K + i, j), t22 = F(K + i, K + j);
        const int n = nv(i), nn = nv(j);
        T1[N + m](n, nn) = t11 + t12 + t21 + t22;
        T2[N + m](n, nn) = t11 + t12 - t21 - t22;
        if (m > 0) {
          T1[N - m](n, nn) = t11 - t12 - t21 + t22;
          T2[N - m](n, nn) = t11 - t12 + t21 - t22;
        }
      }
  }
  // <n m l q | nn m+q> for l = 0..n+nn, by symmetry from the series in the third index
  const auto cgl = [](int n, int m, int nn, int q, std::vector<double>& v) {
    thread_local std::vector<double> c;
    const int lmin = cg_into(n, m, nn, -m - q, c);
    v.assign(static_cast<std::size_t>(n + nn) + 1, 0.0);
    for (std::size_t j = 0; j < c.size(); ++j) {
      const int l = lmin + static_cast<int>(j);
      v[l] = parity(n - m)*std::sqrt((2.0*nn + 1.0)/(2.0*l + 1.0))*c[j];
    }
  };
  // B_k(n)(n1, m) for n1 = 0..n+N, m = -N..N
  std::vector<MatrixXcd> B1(N + 1), B2(N + 1);
#ifdef THEBES_HAVE_OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(thread_count())
#endif
  for (int n = 1; n <= N; ++n) {
    std::vector<double> c;
    MatrixXcd A1 = MatrixXcd::Zero(n + N + 1, N + 1), A2 = MatrixXcd::Zero(n + N + 1, N + 1);
    for (int nn = 1; nn <= N; ++nn) {
      for (int m = 0; m <= std::min(n, nn); ++m) {
        cgl(n, m, nn, 0, c);
        for (int n1 = std::abs(n - nn); n1 <= n + nn; ++n1) {
          const double sg = parity(n + n1 + nn);
          A1(n1, nn) += c[n1]*(m ? T1[N + m](n, nn) + sg*T1[N - m](n, nn) : T1[N](n, nn));
          A2(n1, nn) += c[n1]*(m ? T2[N + m](n, nn) + sg*T2[N - m](n, nn) : T2[N](n, nn));
        }
      }
      const cdouble fa = ipow(nn - n)/std::sqrt(2.0*nn + 1.0);
      A1.col(nn) *= fa;
      A2.col(nn) *= fa;
    }
    B1[n] = B2[n] = MatrixXcd::Zero(n + N + 1, 2*N + 1);
    for (int nn = 1; nn <= N; ++nn)
      for (int m = -n; m <= n; ++m) {
        cgl(n, m, nn, 1 - m, c);
        for (int n1 = std::max(std::abs(n - nn), std::abs(1 - m)); n1 <= n + nn; ++n1) {
          B1[n](n1, N + m) += c[n1]*A1(n1, nn);
          B2[n](n1, N + m) += c[n1]*A2(n1, nn);
        }
      }
  }
  // D sums over n1 of (2 n1 + 1) B(n)(n1, m) conj(B(n')(n1, m')), n1 = |m - 1|..N + min(n, n'); they do not depend on l
  auto overlap = [&](const MatrixXcd& X, const MatrixXcd& Y, int n, int nn, int m, int mm) {
    cdouble s = 0.0;
    for (int n1 = std::abs(m - 1); n1 <= N + std::min(n, nn); ++n1) s += (2.0*n1 + 1.0)*X(n1, N + m)*std::conj(Y(n1, N + mm));
    return s;
  };
  const int W = 2*N + 3;  // m index m + N + 2
  auto at = [&](int n, int nn, int m) { return (static_cast<std::size_t>(n)*(N + 1) + nn)*W + (m + N + 2); };
  const std::size_t sz = static_cast<std::size_t>(N + 1)*(N + 1)*W;
  std::vector<double> D1(sz, 0.0), D2(sz, 0.0), D3(sz, 0.0), D4(sz, 0.0);
  std::vector<cdouble> D5(sz, 0.0);
#ifdef THEBES_HAVE_OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(thread_count())
#endif
  for (int n = 1; n <= N; ++n)
    for (int nn = 1; nn <= N; ++nn) {
      for (int m = -std::min(n, nn); m <= std::min(n, nn); ++m) {
        D1[at(n, nn, m)] = overlap(B1[n], B1[nn], n, nn, m, m).real();
        D2[at(n, nn, m)] = overlap(B2[n], B2[nn], n, nn, m, m).real();
      }
      for (int m = std::max(-n, 2 - nn); m <= std::min(n, nn + 2); ++m) {
        D3[at(n, nn, m)] = overlap(B1[n], B1[nn], n, nn, m, 2 - m).real();
        D4[at(n, nn, m)] = overlap(B2[n], B2[nn], n, nn, m, 2 - m).real();
        D5[at(n, nn, m)] = overlap(B2[n], B1[nn], n, nn, m, 2 - m);
      }
    }
  ScatteringMatrix sm;
  const int Lmax = 2*N;
  for (VectorXd* v : {&sm.alpha1, &sm.alpha2, &sm.alpha3, &sm.alpha4, &sm.beta1, &sm.beta2}) *v = VectorXd::Zero(Lmax + 1);
  const double dk = pi/(k*k*Csca);
  // g_l by pairs (n, n'), with each CG coefficient taken as a series in l
  std::vector<double> g1(Lmax + 1, 0.0), g2(Lmax + 1, 0.0), g3(Lmax + 1, 0.0), g4(Lmax + 1, 0.0);
  std::vector<cdouble> g5(Lmax + 1, 0.0);
  std::vector<double> c, c10, cm12;
  for (int n = 1; n <= N; ++n)
    for (int nn = 1; nn <= N; ++nn) {
      const double ff = std::sqrt((2.0*n + 1.0)/(2.0*nn + 1.0));
      const int mm = std::min(n, nn), lo = std::abs(n - nn), hi = std::min(Lmax, n + nn);
      std::vector<double> dm1(hi + 1, 0.0), dm2(hi + 1, 0.0), dm3(hi + 1, 0.0), dm4(hi + 1, 0.0);
      std::vector<cdouble> dm5(hi + 1, 0.0);
      for (int m = -mm; m <= mm; ++m) {
        cgl(n, m, nn, 0, c);
        for (int l = lo; l <= hi; ++l) {
          dm1[l] += c[l]*D1[at(n, nn, m)];
          dm2[l] += c[l]*D2[at(n, nn, m)];
        }
      }
      for (int m = std::max(-n, 2 - nn); m <= std::min(n, nn + 2); ++m) {
        cgl(n, -m, nn, 2, c);
        for (int l = std::max(lo, 2); l <= hi; ++l) {
          dm3[l] += c[l]*D3[at(n, nn, m)];
          dm4[l] += c[l]*D4[at(n, nn, m)];
          dm5[l] += c[l]*D5[at(n, nn, m)];
        }
      }
      cgl(n, 1, nn, 0, c10);
      cgl(n, -1, nn, 2, cm12);
      for (int l = lo; l <= hi; ++l) {
        const double sg = parity(n + l + nn), s1 = c10[l]*ff;
        g1[l] += s1*dm1[l];
        g2[l] += s1*dm2[l]*sg;
        if (l < 2) continue;
        g5[l] -= s1*dm5[l];
        const double s2 = cm12[l]*ff;
        g3[l] += s2*dm3[l];
        g4[l] += s2*dm4[l]*sg;
      }
    }
  for (int l = 0; l <= Lmax; ++l) {
    const double f = (2.0*l + 1.0)*dk;
    sm.alpha1(l) = f*(g1[l] + g2[l]);
    sm.alpha2(l) = f*(g3[l] + g4[l]);
    sm.alpha3(l) = f*(g3[l] - g4[l]);
    sm.alpha4(l) = f*(g1[l] - g2[l]);
    sm.beta1(l) = 2.0*f*g5[l].real();
    sm.beta2(l) = 2.0*f*g5[l].imag();
  }
  sm.lmax = Lmax;
  sm.g = sm.alpha1(1)/3.0;
  // F(theta) from the expansions in Wigner d functions; F12 and F34 carry the sign of the Bohren-Huffman convention
  n_theta = std::max(n_theta, 2);
  sm.theta = VectorXd::LinSpaced(n_theta, 0.0, pi);
  sm.theta_deg = sm.theta*(180.0/pi);
  for (VectorXd* v : {&sm.F11, &sm.F22, &sm.F33, &sm.F44, &sm.F12, &sm.F34}) *v = VectorXd::Zero(n_theta);
  for (int i = 0; i < n_theta; ++i) {
    const double x = std::cos(sm.theta(i));
    const VectorXd d00 = wigner_d(0, 0, Lmax, x, 1.0);
    const VectorXd d22 = wigner_d(2, 2, Lmax, x, 0.25*(1 + x)*(1 + x));
    const VectorXd d2m2 = wigner_d(2, -2, Lmax, x, 0.25*(1 - x)*(1 - x));
    const VectorXd d02 = wigner_d(0, 2, Lmax, x, std::sqrt(6.0)/4.0*(1 - x*x));
    const double sum = sm.alpha2.dot(d22) + sm.alpha3.dot(d22), dif = sm.alpha2.dot(d2m2) - sm.alpha3.dot(d2m2);
    sm.F11(i) = sm.alpha1.dot(d00);
    sm.F44(i) = sm.alpha4.dot(d00);
    sm.F22(i) = 0.5*(sum + dif);
    sm.F33(i) = 0.5*(sum - dif);
    sm.F12(i) = -sm.beta1.dot(d02);
    sm.F34(i) = -sm.beta2.dot(d02);
  }
  return sm;
}

}  // namespace thebes
