#pragma once

#include "thebes/types.hpp"

namespace thebes {

// Gauss-Legendre nodes and weights on [-1, 1]
struct GaussLegendre {
  VectorXd x;  // nodes in descending order
  VectorXd w;  // weights
};

// Nodes and weights of order n by Newton iteration on P_n
GaussLegendre gauss_legendre(int n);

// Nodes and weights of order n mapped to [a, b]
GaussLegendre gauss_legendre(int n, double a, double b);

// Integration scheme for theta integrals
enum class QuadratureType { Gauss, Rectangle };

// Quadrature in theta on [0, pi]
struct ThetaQuadrature {
  VectorXd theta;   // [T] angles, increasing for Gauss
  VectorXd wTheta;  // [T] weights for integrals over cos(theta)
};

// Builds nNint quadrature points over [0, pi]
ThetaQuadrature prepare_integrals(int nNint, QuadratureType type = QuadratureType::Gauss);

}  // namespace thebes
