#include "thebes/field_coeffs.hpp"

#include <algorithm>
#include <stdexcept>

#include "thebes/angular.hpp"

namespace thebes {

namespace {

// magnetic (M) and electric (N) modes: out_M += MM x_M + sign MN x_N and out_N += sign NM x_M + NN x_N for azimuthal order mm, modes with n <= nmax
void apply(const Subsystem& s, int mm, double sign, int nmax, const VectorXcd& xM, const VectorXcd& xN, VectorXcd& outM,
           VectorXcd& outN) {
  const Eigen::Index a = s.sizeM(), d = s.A.rows();
  auto order = [&](Eigen::Index i) { return i < a ? s.nM[i] : s.nN[i - a]; };
  for (Eigen::Index i = 0; i < d; ++i) {
    if (order(i) > nmax) continue;
    cdouble y = 0.0;
    for (Eigen::Index j = 0; j < d; ++j) {
      if (order(j) > nmax) continue;
      const cdouble x = j < a ? xM(p_index(order(j), mm)) : xN(p_index(order(j), mm));
      y += ((i < a) == (j < a) ? 1.0 : sign)*s.A(i, j)*x;
    }
    (i < a ? outM : outN)(p_index(order(i), mm)) += y;
  }
}

}  // namespace

FieldCoefficients field_coefficients(int nmax, const TRList& tr, const IncidentParams& inc, const IncidentCoefficients* incc) {
  if (tr.empty()) throw std::invalid_argument("field_coefficients: empty T-matrix list");
  const IncidentCoefficients own = incc ? IncidentCoefficients() : incident_coefficients(nmax, inc);
  const IncidentCoefficients& ic = incc ? *incc : own;
  const int P = p_count(nmax);
  FieldCoefficients f;
  f.nmax = nmax;
  f.ainc = ic.ainc;
  f.binc = ic.binc;
  f.anm = VectorXcd::Zero(P);
  f.bnm = VectorXcd::Zero(P);
  f.has_internal = tr.front().has_r;
  if (f.has_internal) {
    f.cnm = VectorXcd::Zero(P);
    f.dnm = VectorXcd::Zero(P);
  }
  for (int m : inc.mvalues) {
    if (m > nmax) continue;
    const auto e = std::find_if(tr.begin(), tr.end(), [m](const TRm& t) { return t.m == m; });
    if (e == tr.end()) throw std::invalid_argument("field_coefficients: T-matrix for m = " + std::to_string(m) + " is missing");
    // -m uses the same matrices with the magnetic-electric couplings negated (Mishchenko et al. 2002, Eq. 5.37)
    for (int mm : m == 0 ? std::vector<int>{0} : std::vector<int>{m, -m}) {
      const double sign = mm < 0 ? -1.0 : 1.0;
      for (const Subsystem* s : {&e->T.even, &e->T.odd}) apply(*s, mm, sign, nmax, f.binc, f.ainc, f.bnm, f.anm);
      if (f.has_internal)
        for (const Subsystem* s : {&e->R.even, &e->R.odd}) apply(*s, mm, sign, nmax, f.binc, f.ainc, f.cnm, f.dnm);
    }
  }
  return f;
}

}  // namespace thebes
