#include "thebes/pq.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "thebes/angular.hpp"

namespace thebes {

BesselProductMode default_mode(const Geometry& geom) {
  return (geom.shape && geom.shape->is_spheroid()) ? BesselProductMode::Spheroid : BesselProductMode::Generic;
}

namespace {

// Angular functions for one m on the quadrature nodes, column n - nmin, rows theta
struct Angular {
  int m = 0, nmin = 1;
  MatrixXd pi, tau, d;
};

Angular angular_for(const PiTau& pt, const ArrayXd& sint, int m, int nmax) {
  Angular a;
  a.m = m;
  a.nmin = std::max(m, 1);
  const Eigen::Index T = sint.size(), K = nmax - a.nmin + 1;
  a.pi.resize(T, K);
  a.tau.resize(T, K);
  a.d.resize(T, K);
  for (int n = a.nmin; n <= nmax; ++n) {
    const int c = n - a.nmin;
    a.pi.col(c) = pt.Pi.col(p_index(n, m)).matrix();
    a.tau.col(c) = pt.Tau.col(p_index(n, m)).matrix();
    if (m == 0)
      a.d.col(c) = pt.P0.col(n - 1).matrix();
    else
      a.d.col(c) = (pt.Pi.col(p_index(n, m))*sint/m).matrix();
  }
  return a;
}

// Contiguous theta samples of product (n, k) of a [X x N x N] tensor
Eigen::Map<const VectorXcd> samples(const Tensor3cd& G, int n, int k) {
  return {&G(0, n - 1, k - 1), G.dim1()};
}

// One mirror-parity subsystem of P or Q (Somerville et al., JQSRT 123, 153, 2013, Eqs. 11-27 with 52-65)
Subsystem subsystem(const BesselProducts& B, const Angular& a, int nmax, int parity, cdouble m, const VectorXd& xw, const VectorXd& w) {
  Subsystem S;
  for (int n = a.nmin; n <= nmax; ++n) ((n + a.m) % 2 == parity ? S.nM : S.nN).push_back(n);
  const Eigen::Index nm = S.sizeM(), nn = S.sizeN();
  S.A.resize(nm + nn, nm + nn);
  const cdouble f = (m - 1.0)*(m + 1.0)/m;
  auto An = [](int n) { return std::sqrt((2.0*n + 1.0)/(2.0*n*(n + 1.0))); };
  auto col = [&](const MatrixXd& M, int n) { return M.col(n - a.nmin); };
  // off-diagonal terms of the same type: L5 (magnetic) and L6 (electric) over the cos(theta) quadrature with x'(theta)
  auto same = [&](int n, int k, bool electric) -> cdouble {
    const double nn1 = n*(n + 1.0), kk1 = k*(k + 1.0);
    const VectorXd u = (nn1*col(a.d, n).cwiseProduct(col(a.tau, k))).cwiseProduct(xw);
    const VectorXd v = (kk1*col(a.tau, n).cwiseProduct(col(a.d, k))).cwiseProduct(xw);
    const cdouble L = electric ? u.cast<cdouble>().dot(samples(B.zetaprimepsiprime_kk, n, k)) -
                                     v.cast<cdouble>().dot(samples(B.zetaprimepsiprime_nn, n, k))
                               : (u - v).cast<cdouble>().dot(samples(B.zetapsi, n, k));
    return I*An(n)*An(k)*f/(nn1 - kk1)*L;
  };
  // diagonal terms, Eqs. 23-27
  auto diag = [&](int n, bool electric) -> cdouble {
    const VectorXd pt2 = col(a.pi, n).cwiseAbs2() + col(a.tau, n).cwiseAbs2();
    const cdouble pre = -I/m*An(n)*An(n);
    if (!electric) return pre*pt2.cwiseProduct(w).cast<cdouble>().dot(B.diag_L1.col(n - 1));
    const cdouble L3 = col(a.d, n).cwiseProduct(col(a.tau, n)).cwiseProduct(xw).cast<cdouble>().dot(B.diag_L3.col(n - 1));
    return pre*pt2.cwiseProduct(w).cast<cdouble>().dot(B.diag_L2.col(n - 1)) - I*f/2.0*(2.0*n + 1.0)*L3;
  };
  // magnetic-electric couplings K1 (Eq. 15) and K2 (Eq. 16)
  auto cross = [&](int n, int k, const Tensor3cd& G, double sign) -> cdouble {
    const VectorXd u = col(a.pi, n).cwiseProduct(col(a.d, k)).cwiseProduct(xw);
    return sign*An(n)*An(k)*f*u.cast<cdouble>().dot(samples(G, n, k));
  };
  for (Eigen::Index i = 0; i < nm; ++i)
    for (Eigen::Index j = 0; j < nm; ++j) S.A(i, j) = i == j ? diag(S.nM[i], false) : same(S.nM[i], S.nM[j], false);
  for (Eigen::Index i = 0; i < nn; ++i)
    for (Eigen::Index j = 0; j < nn; ++j) S.A(nm + i, nm + j) = i == j ? diag(S.nN[i], true) : same(S.nN[i], S.nN[j], true);
  for (Eigen::Index i = 0; i < nm; ++i)
    for (Eigen::Index j = 0; j < nn; ++j) {
      S.A(i, nm + j) = cross(S.nM[i], S.nN[j], B.zetapsiprime, 1.0);
      S.A(nm + j, i) = cross(S.nN[j], S.nM[i], B.zetaprimepsi, -1.0);
    }
  return S;
}

}  // namespace

PQList calculate_pq(int nmax, const std::vector<int>& mvalues, const Geometry& geom, double k, cdouble m, int nb,
                    BesselProductMode mode) {
  if (nmax < 1) throw std::invalid_argument("calculate_pq: nmax must be >= 1");
  if (geom.grid != ThetaGrid::Gauss) throw std::invalid_argument("calculate_pq: geometry needs quadrature weights");
  const ArrayXd x = (geom.r*k).array();
  const VectorXd xw = (geom.drdt*k).cwiseProduct(geom.wTheta);  // x'(theta) times the weight
  const PiTau pt = pi_tau(nmax, ArrayXd(geom.theta.array()));
  const ArrayXd sint = geom.theta.array().sin();
  BesselProducts bx, bp;
  modified_bessel_products(nmax, m, x, std::max(nb, nmax), mode, bx, bp);
  PQList out;
  for (int mu : mvalues) {
    if (std::max(mu, 1) > nmax) continue;
    const Angular a = angular_for(pt, sint, mu, nmax);
    PQm e;
    e.m = e.P.m = e.Q.m = mu;
    e.Q.even = subsystem(bx, a, nmax, 0, m, xw, geom.wTheta);
    e.Q.odd = subsystem(bx, a, nmax, 1, m, xw, geom.wTheta);
    e.P.even = subsystem(bp, a, nmax, 0, m, xw, geom.wTheta);
    e.P.odd = subsystem(bp, a, nmax, 1, m, xw, geom.wTheta);
    out.push_back(std::move(e));
  }
  return out;
}

}  // namespace thebes
