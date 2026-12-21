#include "thebes/mode_matrix.hpp"

#include <algorithm>
#include <stdexcept>

namespace thebes {

namespace {

// Orders n of one mode type in a subsystem: n + m has the given parity
std::vector<int> orders(int m, int nmax, int parity) {
  std::vector<int> v;
  for (int n = std::max(m, 1); n <= nmax; ++n)
    if ((n + m) % 2 == parity) v.push_back(n);
  return v;
}

// Gathers one subsystem from the four full blocks; position of n is n - nmin
Subsystem gather(int m, const MatrixXcd& MM, const MatrixXcd& MN, const MatrixXcd& NM, const MatrixXcd& NN, int parity) {
  const int nmin = std::max(m, 1), nmax = nmin + static_cast<int>(MM.rows()) - 1;
  Subsystem s;
  s.nM = orders(m, nmax, parity);
  s.nN = orders(m, nmax, 1 - parity);
  const Eigen::Index a = s.sizeM(), b = s.sizeN();
  s.A.resize(a + b, a + b);
  for (Eigen::Index i = 0; i < a + b; ++i) {
    const bool iM = i < a;
    const int ni = (iM ? s.nM[i] : s.nN[i - a]) - nmin;
    for (Eigen::Index j = 0; j < a + b; ++j) {
      const bool jM = j < a;
      const int nj = (jM ? s.nM[j] : s.nN[j - a]) - nmin;
      s.A(i, j) = iM ? (jM ? MM(ni, nj) : MN(ni, nj)) : (jM ? NM(ni, nj) : NN(ni, nj));
    }
  }
  return s;
}

// Writes a subsystem back into the full [MM MN; NM NN] matrix of size 2 Nm
void scatter(const Subsystem& s, int nmin, int Nm, MatrixXcd& F) {
  const Eigen::Index a = s.sizeM(), b = s.sizeN();
  auto pos = [&](Eigen::Index i) { return i < a ? s.nM[i] - nmin : Nm + s.nN[i - a] - nmin; };
  for (Eigen::Index i = 0; i < a + b; ++i)
    for (Eigen::Index j = 0; j < a + b; ++j) F(pos(i), pos(j)) = s.A(i, j);
}

// Keeps the modes with n <= nmax
Subsystem cut(const Subsystem& s, int nmax) {
  std::vector<Eigen::Index> keep;
  Subsystem r;
  for (std::size_t i = 0; i < s.nM.size(); ++i)
    if (s.nM[i] <= nmax) { r.nM.push_back(s.nM[i]); keep.push_back(static_cast<Eigen::Index>(i)); }
  for (std::size_t i = 0; i < s.nN.size(); ++i)
    if (s.nN[i] <= nmax) { r.nN.push_back(s.nN[i]); keep.push_back(s.sizeM() + static_cast<Eigen::Index>(i)); }
  const Eigen::Index k = static_cast<Eigen::Index>(keep.size());
  r.A.resize(k, k);
  for (Eigen::Index i = 0; i < k; ++i)
    for (Eigen::Index j = 0; j < k; ++j) r.A(i, j) = s.A(keep[i], keep[j]);
  return r;
}

ModeMatrix cut(const ModeMatrix& M, int nmax) { return {M.m, cut(M.even, nmax), cut(M.odd, nmax)}; }

// T and R of one subsystem; LU of the equilibrated Q^T pivots on the columns of Q
void solve(const Subsystem& P, const Subsystem& Q, Subsystem& T, Subsystem* R) {
  T.nM = Q.nM;
  T.nN = Q.nN;
  if (Q.A.size() == 0) {
    T.A.resize(0, 0);
    if (R) *R = T;
    return;
  }
  // row and column equilibration: Q = Dr Qs Dc, so Q^-1 = Dc^-1 Qs^-1 Dr^-1
  const VectorXd r = Q.A.cwiseAbs().rowwise().maxCoeff();
  const MatrixXcd Qr = r.cwiseInverse().asDiagonal()*Q.A;
  const VectorXd c = Qr.cwiseAbs().colwise().maxCoeff().transpose();
  const MatrixXcd Qs = Qr*c.cwiseInverse().asDiagonal();
  const Eigen::PartialPivLU<MatrixXcd> lu(Qs.transpose());
  const MatrixXcd Pc = P.A*c.cwiseInverse().asDiagonal();
  T.A = -lu.solve(Pc.transpose()).transpose()*r.cwiseInverse().asDiagonal();
  if (R) {
    R->nM = Q.nM;
    R->nN = Q.nN;
    R->A = c.cwiseInverse().asDiagonal()*lu.inverse().transpose()*r.cwiseInverse().asDiagonal();
  }
}

// Copies entries with n > n' from their reciprocal partners; magnetic-electric pairs change sign
void reciprocal(Subsystem& s) {
  const Eigen::Index a = s.sizeM(), d = s.A.rows();
  auto order = [&](Eigen::Index i) { return i < a ? s.nM[i] : s.nN[i - a]; };
  for (Eigen::Index i = 0; i < d; ++i)
    for (Eigen::Index j = 0; j < d; ++j)
      if (order(i) > order(j)) s.A(i, j) = ((i < a) == (j < a) ? 1.0 : -1.0)*s.A(j, i);
}

}  // namespace

ModeMatrix split_parity(int m, const MatrixXcd& MM, const MatrixXcd& MN, const MatrixXcd& NM, const MatrixXcd& NN) {
  return {m, gather(m, MM, MN, NM, NN, 0), gather(m, MM, MN, NM, NN, 1)};
}

MatrixXcd full_matrix(const ModeMatrix& M, VectorXi* nvec) {
  const int nmin = std::max(M.m, 1);
  const int Nm = static_cast<int>(M.even.A.rows() + M.odd.A.rows())/2;
  MatrixXcd F = MatrixXcd::Zero(2*Nm, 2*Nm);
  scatter(M.even, nmin, Nm, F);
  scatter(M.odd, nmin, Nm, F);
  if (nvec) *nvec = VectorXi::LinSpaced(Nm, nmin, nmin + Nm - 1);
  return F;
}

int max_order(const TRList& tr) {
  int n = 0;
  for (const auto& e : tr)
    for (const Subsystem* s : {&e.T.even, &e.T.odd})
      for (const auto* v : {&s->nM, &s->nN})
        if (!v->empty()) n = std::max(n, v->back());
  return n;
}

TRList tr_from_pq(const PQList& pq, bool get_r) {
  TRList out;
  out.reserve(pq.size());
  for (const auto& e : pq) {
    TRm t;
    t.m = t.T.m = t.R.m = e.m;
    t.has_r = get_r;
    solve(e.P.even, e.Q.even, t.T.even, get_r ? &t.R.even : nullptr);
    solve(e.P.odd, e.Q.odd, t.T.odd, get_r ? &t.R.odd : nullptr);
    out.push_back(std::move(t));
  }
  return out;
}

PQList truncate(const PQList& pq, int nmax) {
  PQList out;
  for (const auto& e : pq)
    if (e.m <= nmax) out.push_back({e.m, cut(e.P, nmax), cut(e.Q, nmax)});
  return out;
}

TRList truncate(const TRList& tr, int nmax) {
  TRList out;
  for (const auto& e : tr) {
    if (e.m > nmax) continue;
    TRm t;
    t.m = e.m;
    t.has_r = e.has_r;
    t.T = cut(e.T, nmax);
    if (e.has_r) t.R = cut(e.R, nmax);
    out.push_back(std::move(t));
  }
  return out;
}

void symmetrize(TRList& tr) {
  for (auto& e : tr) {
    reciprocal(e.T.even);
    reciprocal(e.T.odd);
  }
}

}  // namespace thebes
