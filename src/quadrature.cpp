#include "thebes/quadrature.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

namespace thebes {

namespace {

// P_n(x) and P_n'(x) by the three-term recurrence
void legendre(int n, double x, double& p, double& dp) {
  double p0 = 1.0, p1 = x;
  for (int k = 2; k <= n; ++k) {
    const double p2 = ((2.0*k - 1.0)*x*p1 - (k - 1.0)*p0)/k;
    p0 = p1;
    p1 = p2;
  }
  p = n == 0 ? 1.0 : p1;
  dp = n == 0 ? 0.0 : n*(p0 - x*p1)/(1.0 - x*x);
}

}  // namespace

GaussLegendre gauss_legendre(int n) {
  if (n < 1) throw std::invalid_argument("gauss_legendre: n must be >= 1");
  GaussLegendre gl;
  gl.x.resize(n);
  gl.w.resize(n);
  const double eps = std::numeric_limits<double>::epsilon();
  // roots in (0, 1) by Newton from Tricomi's estimate; the others follow by symmetry
  for (int i = 0; i < (n + 1)/2; ++i) {
    double x = std::cos(pi*(i + 0.75)/(n + 0.5)), p = 0.0, dp = 0.0;
    for (int it = 0; it < 100; ++it) {
      legendre(n, x, p, dp);
      const double dx = p/dp;
      x -= dx;
      if (std::abs(dx) <= eps*std::abs(x)) break;
    }
    legendre(n, x, p, dp);
    const double w = 2.0/((1.0 - x*x)*dp*dp);
    gl.x(i) = x;
    gl.x(n - 1 - i) = -x;
    gl.w(i) = gl.w(n - 1 - i) = w;
  }
  if (n % 2 == 1) gl.x(n/2) = 0.0;
  return gl;
}

GaussLegendre gauss_legendre(int n, double a, double b) {
  GaussLegendre gl = gauss_legendre(n);
  gl.x = 0.5*(a + b) + 0.5*(b - a)*gl.x.array();
  gl.w *= 0.5*(b - a);
  return gl;
}

ThetaQuadrature prepare_integrals(int nNint, QuadratureType type) {
  if (nNint < 2) throw std::invalid_argument("prepare_integrals: nNint must be >= 2");
  ThetaQuadrature q;
  if (type == QuadratureType::Gauss) {
    const GaussLegendre gl = gauss_legendre(nNint);
    q.theta = gl.x.array().acos();
    q.wTheta = gl.w;
  } else {
    q.theta = VectorXd::LinSpaced(nNint, 0.0, pi);
    q.wTheta = (pi/(nNint - 1))*q.theta.array().sin();
  }
  return q;
}

}  // namespace thebes
