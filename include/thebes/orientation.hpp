#pragma once

#include <array>
#include <vector>

#include "thebes/cross_sections.hpp"
#include "thebes/mode_matrix.hpp"

namespace thebes {

// Particle axis relative to the beam: the beam travels along the lab z axis and the polarization reference is the lab x axis
struct Orientation {
  double beta = 0.0;    // angle between the particle axis and the beam (rad)
  double alpha = 0.0;   // azimuth of the axis around the beam, measured from the lab x axis (rad)
  double spread = 0.0;  // angular spread of the axis (rad), von Mises-Fisher with kappa = 1/spread^2; 0 means aligned
  int n_gamma = 16;     // quadrature points in the angle between the axis and its mean direction (spread > 0)
  int n_psi = 24;       // quadrature points in the azimuth around the mean direction (spread > 0)
};

// Stokes vector of the incident beam in the lab frame: Q > 0 along x, U > 0 along +45 deg, V = -2 Im(Ex Ey*)
struct Stokes {
  double I = 1.0, Q = 0.0, U = 0.0, V = 0.0;
};

// Cross sections for the beam, and their polarization dependence C = K[0] + K[1] Q/I + K[2] U/I + K[3] V/I
struct OrientedCrossSections {
  CrossSections c;
  std::array<double, 4> Kext{};
  std::array<double, 4> Ksca{};
  std::array<double, 4> Kabs{};
};

// One direction of the particle axis and its weight
struct AxisSample {
  double beta = 0.0;
  double alpha = 0.0;
  double weight = 1.0;
};

// Axis directions and weights (adding up to 1) that represent the orientation distribution
std::vector<AxisSample> orientation_samples(const Orientation& o);

// Cross sections (and efficiencies for r_v > 0) for a fixed or partially aligned particle; tr must hold every m up to nmax
OrientedCrossSections oriented_cross_sections(double k, int nmax, const TRList& tr, const Orientation& o, const Stokes& st,
                                              double r_v = 0.0);

}  // namespace thebes
