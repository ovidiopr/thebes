#pragma once

#include <vector>

#include "thebes/mode_matrix.hpp"

namespace thebes {

// Orientation-averaged scattering matrix and its expansion coefficients (Mishchenko 2002, Eqs. 4.75-4.80)
struct ScatteringMatrix {
  int lmax = 0;                                   // highest expansion order kept
  double g = 0.0;                                 // asymmetry parameter <cos theta>
  VectorXd alpha1, alpha2, alpha3, alpha4;        // [2N+1] expansion coefficients, index l
  VectorXd beta1, beta2;                          // [2N+1]
  VectorXd theta, theta_deg;                      // [n_theta] scattering angles from 0 to pi
  VectorXd F11, F22, F33, F44, F12, F34;          // [n_theta] scattering matrix elements
};

// Clebsch-Gordan coefficients <a alpha b beta | J, alpha + beta> for J = Jmin..a+b
std::vector<double> clebsch_gordan(int a, int alpha, int b, int beta, int& Jmin);

// Orientation-averaged scattering matrix for host wavenumber k (Mishchenko, JOSA A 8, 871, 1991); tr must hold m = 0..nmax
ScatteringMatrix scattering_matrix_oa(const TRList& tr, double k, double Csca, int n_theta = 2);

}  // namespace thebes
