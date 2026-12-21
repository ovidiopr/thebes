#pragma once

#include <vector>

#include "thebes/field_coeffs.hpp"
#include "thebes/geometry.hpp"

namespace thebes {

// Field components E_r, E_theta, E_phi for each m = -N..N (row m+N) and angle (column); E = sum_m E_m exp(i m phi)
struct FieldByM {
  MatrixXcd Er, Et, Ef;  // [2N+1 x T]
};

// E = sum a_nm N_nm + b_nm M_nm on r(theta) for the wavenumber k; regular (j) or outgoing (h1) VSHs
FieldByM vsh_field(cdouble k, const VectorXcd& anm, const VectorXcd& bnm, int nmax, const VectorXd& r, const VectorXd& theta,
                   bool outgoing);

// Surface field just outside the particle and its surface averages
struct SurfaceField {
  FieldByM E;
  VectorXd theta, r;
  double area = 0.0;    // surface area from the quadrature
  double E2 = 0.0;      // <|E|^2>
  double E2perp = 0.0;  // <|E_perp|^2>, normal component
  double E2par = 0.0;   // <|E_par|^2>, tangential component
  double Eabs = 0.0;    // <|E|>
  double E4 = 0.0;      // <|E|^4>
  bool has_averages = false;
};

// Surface field for host wavenumber k and relative index m on a full-range (0, pi) geometry; averages need quadrature weights
SurfaceField surface_field(const FieldCoefficients& f, double k, cdouble m, const Geometry& full_range);

// Surface field on nquad Gauss points per half range of the shape
SurfaceField surface_field(const FieldCoefficients& f, double k, cdouble m, const ShapePtr& shape, int nquad);

// E_r, E_theta, E_phi at azimuth phi0 for all theta; [3 x T]
MatrixXcd field_for_phi(const FieldByM& E, double phi0);

// |E|^2(theta) at the azimuths phi0; [F x T]
MatrixXd theta_dep_intensity(const FieldByM& E, const std::vector<double>& phi0);

// Cartesian E and H at points, [3 x P] each; H in units of E0/Z, with Z the impedance of the host
struct NearField {
  MatrixXcd E, H;
  std::vector<bool> inside;  // point inside the particle surface
};

// Quadrature of the surface integral used near the particle; values <= 0 are chosen from nmax
struct NearFieldOptions {
  int nquad = 0;          // Gauss points in theta per half range
  int nphi = 0;           // equally spaced points in phi
  double r_series = 0.0;  // the scattered-field series is used beyond this radius (default 1.5 r_max)
};

// Near field at the points (x, y, z) of the particle frame (low level) for the incident plane wave inc (E0 = 1) and host wavenumber k:
// internal field inside the surface (needs the internal coefficients), incident plus scattered field outside; the scattered
// series is used far from the particle and the Stratton-Chu integral of the surface field closer to it
NearField near_field(const FieldCoefficients& f, const IncidentParams& inc, double k, cdouble m, const ShapePtr& shape, const VectorXd& x,
                     const VectorXd& y, const VectorXd& z, const NearFieldOptions& opts = {});

// Near field at the points (x, y, z) of the lab frame for the lab-frame wave inc, with E and H in lab components; f must hold the
// coefficients for make_incident(inc, nmax)
NearField near_field(const FieldCoefficients& f, const Incidence& inc, double k, cdouble m, const ShapePtr& shape, const VectorXd& x,
                     const VectorXd& y, const VectorXd& z, const NearFieldOptions& opts = {});

}  // namespace thebes
