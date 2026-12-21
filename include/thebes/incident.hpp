#pragma once

#include <string>
#include <vector>

#include "thebes/types.hpp"

namespace thebes {

// Linearly polarized plane wave in the lab frame, as in scattnlay: the wave travels along +z with E = cos(psi) x + sin(psi) y, and
// the symmetry axis of the particle points along (sin(beta) cos(alpha), sin(beta) sin(alpha), cos(beta)); all angles in radians.
// The default (beta = 0, psi = 0) is a wave along the axis with E along x.
struct Incidence {
  double beta = 0.0;   // angle between the particle axis and the beam
  double alpha = 0.0;  // azimuth of the axis from the lab x axis
  double psi = 0.0;    // polarization angle from the lab x axis: 0 for E along x, pi/2 for E along y
};

// Axes of the particle frame in lab coordinates (columns x_p, y_p, z_p): the lab frame turned by alpha about z, then by beta
// about the new y axis, so that z_p is the particle axis; v_lab = R v_particle and v_particle = R^T v_lab
Eigen::Matrix3d particle_axes(double beta, double alpha);

// Incident plane wave in the particle frame, where the T-matrix is defined (low level, used by the equations)
struct IncidentParams {
  double theta_inc = 0.0;      // polar angle of the wavevector
  double phi_inc = 0.0;        // azimuthal angle of the wavevector
  double alpha_pol = 0.0;      // polarization angle: E = cos(alpha_pol) e_theta + sin(alpha_pol) e_phi
  std::vector<int> mvalues;    // azimuthal orders |m| needed
};

// Particle-frame incidence from its angles
IncidentParams make_incident(double theta_inc, double phi_inc, double alpha_pol, int nmax);

// Particle-frame incidence of the lab-frame wave inc: theta_inc = beta, phi_inc = pi, alpha_pol = psi - alpha + pi; a wave along
// the axis (sin(beta) = 0) only excites |m| = 1
IncidentParams make_incident(const Incidence& inc, int nmax);

// Expansion coefficients of the incident wave, E0 = 1 (Mishchenko 2002, Eqs. C.57-C.58, with a and b swapped to Bohren & Huffman's names)
struct IncidentCoefficients {
  VectorXcd ainc;  // [P] p_index(n, m), electric (N)
  VectorXcd binc;  // [P] magnetic (M)
};

// Coefficients for n = 1..nmax
IncidentCoefficients incident_coefficients(int nmax, const IncidentParams& inc);

}  // namespace thebes
