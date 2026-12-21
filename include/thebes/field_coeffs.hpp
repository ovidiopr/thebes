#pragma once

#include "thebes/incident.hpp"
#include "thebes/mode_matrix.hpp"

namespace thebes {

// Expansion coefficients, all [P] with p_index(n, m), named as in Bohren & Huffman (1983):
// incident ainc (electric, N) and binc (magnetic, M); scattered anm (N) and bnm (M); internal cnm (M) and dnm (N)
struct FieldCoefficients {
  int nmax = 0;
  VectorXcd ainc, binc, anm, bnm, cnm, dnm;
  bool has_internal = false;
};

// Field coefficients for a fixed orientation; internal ones only if tr has R
FieldCoefficients field_coefficients(int nmax, const TRList& tr, const IncidentParams& inc, const IncidentCoefficients* incc = nullptr);

}  // namespace thebes
