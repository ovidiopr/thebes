#pragma once

#include "thebes/field_coeffs.hpp"
#include "thebes/mode_matrix.hpp"

namespace thebes {

// Cross-sections, efficiencies Q = C/(pi r_v^2) for the volume-equivalent radius r_v, and albedo Csca/Cext
struct CrossSections {
  double Cext = 0.0;
  double Csca = 0.0;
  double Cabs = 0.0;
  double Qext = 0.0;
  double Qsca = 0.0;
  double Qabs = 0.0;
  double Albedo = 0.0;
};

// Fills the efficiencies and albedo from the cross-sections; efficiencies stay zero if r_v <= 0
void set_efficiencies(CrossSections& c, double r_v);

// Orientation-averaged cross-sections from the T-matrix (Mishchenko et al. 2002, Eqs. 5.107, 5.141)
CrossSections average_cross_sections(double k, const TRList& tr, double r_v = 0.0);

// Cross-sections for a fixed orientation from field coefficients (Mishchenko et al. 2002, Eq. 5.18)
CrossSections fixed_cross_sections(double k, const FieldCoefficients& f, double r_v = 0.0);

}  // namespace thebes
