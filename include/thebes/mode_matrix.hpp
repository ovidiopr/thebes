#pragma once

#include <vector>

#include "thebes/types.hpp"

namespace thebes {

// Matrix restricted to modes of one mirror parity for given m: magnetic orders nM first, then electric orders nN
struct Subsystem {
  std::vector<int> nM, nN;
  MatrixXcd A;

  Eigen::Index sizeM() const { return static_cast<Eigen::Index>(nM.size()); }
  Eigen::Index sizeN() const { return static_cast<Eigen::Index>(nN.size()); }
  auto MM() { return A.topLeftCorner(sizeM(), sizeM()); }
  auto MN() { return A.topRightCorner(sizeM(), sizeN()); }
  auto NM() { return A.bottomLeftCorner(sizeN(), sizeM()); }
  auto NN() { return A.bottomRightCorner(sizeN(), sizeN()); }
  auto MM() const { return A.topLeftCorner(sizeM(), sizeM()); }
  auto MN() const { return A.topRightCorner(sizeM(), sizeN()); }
  auto NM() const { return A.bottomLeftCorner(sizeN(), sizeM()); }
  auto NN() const { return A.bottomRightCorner(sizeN(), sizeN()); }
};

// Both parity subsystems for given m; in `even` the magnetic modes have n + m even
struct ModeMatrix {
  int m = 0;
  Subsystem even, odd;
};

// P and Q for one m
struct PQm {
  int m = 0;
  ModeMatrix P, Q;
};

// T (and R if computed) for one m
struct TRm {
  int m = 0;
  ModeMatrix T;
  bool has_r = false;
  ModeMatrix R;
};

using PQList = std::vector<PQm>;
using TRList = std::vector<TRm>;

// Splits [MM MN; NM NN] blocks over n = max(m,1)..nmax into the two parity subsystems
ModeMatrix split_parity(int m, const MatrixXcd& MM, const MatrixXcd& MN, const MatrixXcd& NM, const MatrixXcd& NN);

// Full matrix [MM MN; NM NN] over n = max(m,1)..nmax; nvec receives the n values of each block
MatrixXcd full_matrix(const ModeMatrix& M, VectorXi* nvec = nullptr);

// Largest multipole order held by a T list
int max_order(const TRList& tr);

// T = -P Q^-1 and optionally R = Q^-1 for every m (Waterman 1971)
TRList tr_from_pq(const PQList& pq, bool get_r);

// Keeps orders n <= nmax and m <= nmax
PQList truncate(const PQList& pq, int nmax);
TRList truncate(const TRList& tr, int nmax);

// Enforces reciprocity on T from its entries with n <= n', the accurate ones (Somerville et al., JQSRT 160, 29, 2015)
void symmetrize(TRList& tr);

}  // namespace thebes
