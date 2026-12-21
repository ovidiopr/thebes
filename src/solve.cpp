#include "thebes/solve.hpp"

#include <algorithm>
#include <cmath>
#include <exception>
#include <limits>
#include <memory>
#include <new>
#include <sstream>
#include <stdexcept>

#include "thebes/parallel.hpp"
#include "thebes/pq.hpp"

namespace thebes {

BesselProductMode product_mode(const Options& opts, const Shape& shape) {
  switch (opts.algorithm) {
    case Algorithm::Spheroid:
      if (!shape.is_spheroid()) throw std::invalid_argument("Spheroid algorithm requested for a non-spheroidal shape");
      return BesselProductMode::Spheroid;
    case Algorithm::Generic:
      return BesselProductMode::Generic;
    default:
      return shape.is_spheroid() ? BesselProductMode::Spheroid : BesselProductMode::Generic;
  }
}

namespace {

std::vector<int> all_m(int N) {
  std::vector<int> v(static_cast<std::size_t>(N) + 1);
  for (int mu = 0; mu <= N; ++mu) v[mu] = mu;
  return v;
}

void say(const Options& o, const std::string& msg) {
  if (o.log) o.log(msg);
}

// Largest relative difference of two F+/x tables on the entries n, k <= Nreq (NaN entries skipped)
double table_change(const Tensor3cd& a, const Tensor3cd& b, int Nreq) {
  double worst = 0.0;
  for (int k = 0; k <= Nreq; ++k)
    for (int n = k % 2; n <= Nreq; n += 2) {
      const double v = std::abs(a(n, k, 0)/b(n, k, 0) - 1.0);
      if (std::isfinite(v)) worst = std::max(worst, v);
    }
  return worst;
}

// Fewest rows (>= Nreq) for F+/x up to Nreq at one x: a converged reference first, then bisection
int rows_for_products(int Nreq, cdouble m, double x, double acc) {
  const ArrayXd xv = ArrayXd::Constant(1, x);
  int hi = Nreq + 16;
  Tensor3cd ref = fplus_over_x(hi, m, xv);
  for (;; hi += 16) {
    if (hi > 500) throw std::runtime_error("estimate_nb: Bessel products did not converge");
    const Tensor3cd next = fplus_over_x(hi + 16, m, xv);
    const bool converged = table_change(ref, next, Nreq) < acc;
    ref = next;
    if (converged) break;
  }
  int lo = Nreq;
  if (table_change(fplus_over_x(lo, m, xv), ref, Nreq) < acc) return lo;
  while (hi - lo > 1) {
    const int mid = (lo + hi)/2;
    (table_change(fplus_over_x(mid, m, xv), ref, Nreq) < acc ? hi : lo) = mid;
  }
  return hi;
}

}  // namespace

int estimate_nb(int nq, const Geometry& geom, const std::vector<double>& k, const std::vector<cdouble>& m, double acc) {
  // the largest x with the smallest and the largest |m| bound the rows needed by every wavelength
  if (k.empty() || m.empty()) throw std::invalid_argument("estimate_nb: empty k or m");
  const double xmax = *std::max_element(k.begin(), k.end())*geom.r.maxCoeff();
  auto by_abs = [](const cdouble& a, const cdouble& b) { return std::abs(a) < std::abs(b); };
  const cdouble mmin = *std::min_element(m.begin(), m.end(), by_abs), mmax = *std::max_element(m.begin(), m.end(), by_abs);
  return std::max(rows_for_products(nq, mmax, xmax, acc), rows_for_products(nq, mmin, xmax, acc));
}

int estimate_delta(const Geometry& geom, double k, cdouble m, int nqmax, double* err, BesselProductMode mode) {
  constexpr double kRoundOff = 1e-14;
  // smallest nq at which the n, n' <= 2 block of T (m = 1) stops changing, down to round-off
  const PQList pq = calculate_pq(nqmax, {1}, geom, k, m, nqmax, mode);
  MatrixXcd prev;
  double best = std::numeric_limits<double>::infinity();
  int bestNQ = -1, worse = 0;
  for (int nq = 3; nq <= nqmax; ++nq) {
    const MatrixXcd F = full_matrix(tr_from_pq(truncate(pq, nq), false)[0].T);
    const Eigen::Index Nm = F.rows()/2;
    MatrixXcd low(4, 4);
    low << F.block(0, 0, 2, 2), F.block(0, Nm, 2, 2), F.block(Nm, 0, 2, 2), F.block(Nm, Nm, 2, 2);
    if (prev.size()) {
      const double change = (low - prev).cwiseAbs().maxCoeff()/low.cwiseAbs().maxCoeff();
      // the first nq at round-off level, so that the estimate is the same on every platform
      if (change < kRoundOff) {
        best = change;
        bestNQ = nq - 1;
        break;
      }
      if (change < best) {
        best = change;
        bestNQ = nq - 1;
        worse = 0;
      } else if (++worse == 4) {
        break;
      }
    }
    prev = low;
  }
  if (err) *err = bestNQ < 0 ? 0.0 : best;
  return best < 1e-6 ? bestNQ : -1;
}

namespace {

// Orders for the Bessel products: nq for the generic path, estimated (at least nq) for spheroids
int bessel_orders(BesselProductMode mode, int nq, int nb, const Geometry& geom, const std::vector<double>& k,
                  const std::vector<cdouble>& m) {
  if (mode == BesselProductMode::Generic) return nq;
  return std::max(nq, nb > 0 ? nb : estimate_nb(nq, geom, k, m));
}

// T (and R) for orders up to nmax from P and Q computed with nq multipoles
TRList t_matrix(const Geometry& geom, double k, cdouble m, int nmax, int nq, int nb, const std::vector<int>& mvalues, BesselProductMode mode,
                bool get_r, bool symmetric) {
  TRList tr = truncate(tr_from_pq(calculate_pq(nq, mvalues, geom, k, m, nb, mode), get_r), nmax);
  if (symmetric) symmetrize(tr);
  return tr;
}

}  // namespace

void check_params(const Params& p, const char* caller, bool fixed) {
  const std::string c(caller);
  if (!p.shape) throw std::invalid_argument(c + ": no shape");
  if (!(p.k > 0.0) || !std::isfinite(p.k)) throw std::invalid_argument(c + ": k must be positive and finite");
  if (!std::isfinite(p.m.real()) || !std::isfinite(p.m.imag())) throw std::invalid_argument(c + ": m must be finite");
  if (p.nmax > kMaxNmax || (fixed && p.nmax < 1))
    throw std::invalid_argument(c + ": nmax must be " + (fixed ? "between 1 and " : "at most ") + std::to_string(kMaxNmax));
  if (p.nquad > kMaxNquad) throw std::invalid_argument(c + ": nquad must be at most " + std::to_string(kMaxNquad));
}

SolveTResult solve_t(const Params& p, const Options& opts, const Geometry* geom_in) {
  check_params(p, "solve_t", true);
  const Geometry geom = geom_in ? *geom_in : make_geometry(p.shape, p.nquad);
  const BesselProductMode mode = product_mode(opts, *p.shape);
  SolveTResult res;
  res.delta = opts.delta;
  if (res.delta < 0) {
    double e = 0;
    res.delta = estimate_delta(geom, p.k, p.m, 80, &e, mode);
    if (res.delta < 0) throw std::runtime_error("solve_t: delta could not be found; choose delta manually");
    say(opts, "delta = " + std::to_string(res.delta) + " (relative change of the low-order T block " + std::to_string(e) + ")");
  }
  res.nq = p.nmax + res.delta;
  res.nb = bessel_orders(mode, res.nq, opts.nb, geom, {p.k}, {p.m});
  const std::vector<int> mv = opts.mvalues.empty() ? all_m(p.nmax) : opts.mvalues;
  say(opts, "T-matrix for " + std::to_string(mv.size()) + " values of m with nq = " + std::to_string(res.nq) + ", nb = " + std::to_string(res.nb) +
                ", nquad = " + std::to_string(geom.nquad));
  res.tr = t_matrix(geom, p.k, p.m, p.nmax, res.nq, res.nb, mv, mode, opts.get_r, opts.symmetric_t);
  res.oa = average_cross_sections(p.k, res.tr, geom.r_v);
  if (p.m.imag() >= 0.0 && res.oa.Cabs < -1e-6*std::abs(res.oa.Cext))
    say(opts, "Warning: negative absorption (Cabs/Cext = " + std::to_string(res.oa.Cabs/res.oa.Cext) + "), loss of precision; reduce nmax + delta");
  return res;
}

namespace {
// Estimated relative error above which an automatic nmax is refused: double precision cannot handle the particle
constexpr double kUsableError = 0.5;
}  // namespace

int wiscombe_nmax(double x) {
  // Wiscombe, Appl. Opt. 19, 1505 (1980), doi:10.1364/AO.19.001505: number of terms of the Mie series for size parameter x
  if (!(x > 0.0)) return 1;
  if (x <= 8.0) return static_cast<int>(std::ceil(x + 4.0*std::cbrt(x) + 1.0));
  if (x < 4200.0) return static_cast<int>(std::ceil(x + 4.05*std::cbrt(x) + 2.0));
  return static_cast<int>(std::ceil(x + 4.0*std::cbrt(x) + 2.0));
}

namespace {

// delta from the options, or estimated for this geometry
int resolve_delta(const Params& p, const Options& opts, const Geometry& geom) {
  if (opts.delta >= 0) return opts.delta;
  const int D = estimate_delta(geom, p.k, p.m, 80, nullptr, product_mode(opts, *p.shape));
  if (D < 0) throw std::runtime_error("delta could not be found; choose delta manually");
  return D;
}

// Fewest quadrature points tried: four per smooth segment and four per unit of aspect ratio
int nquad_floor(const Shape& s) {
  const int segments = static_cast<int>(s.breakpoints().size()) + 1;
  return std::max({16, 8*segments, static_cast<int>(std::ceil(4.0*s.aspect_ratio()))});
}

// Largest nquad that the convergence in nquad tries
constexpr int kMaxConvergeNquad = 4000;

// <Cext> from azimuthal orders 0 and 1; cabs receives <Cabs>
double cext01(const Params& p, const Options& o01, int nmax, int nquad, double& cabs) {
  Params q = p;
  q.nmax = nmax;
  q.nquad = nquad;
  const CrossSections c = solve_t(q, o01).oa;
  cabs = c.Cabs;
  return c.Cext;
}

// nquad for one nmax: nquad grows by 1.5 from nq0 until <Cext> changes by less than acc, or stops improving (round-off floor).
// Returns the best nquad; c receives <Cext> there, change its relative change to 1.5 nquad, cabs <Cabs>
int converge_nquad(const Params& p, const Options& o01, int nmax, int nq0, double acc, double& c, double& change, double& cabs) {
  int nq = nq0, best = nq0, stall = 0;
  double cur = cext01(p, o01, nmax, nq, cabs), bestChange = std::numeric_limits<double>::infinity();
  c = cur;
  double bestCabs = cabs;
  for (int it = 0; it < 16 && nq < kMaxConvergeNquad; ++it) {
    const int next = static_cast<int>(std::ceil(1.5*nq));
    double cabs2 = 0;
    const double c2 = cext01(p, o01, nmax, next, cabs2);
    const double ch = std::abs(c2/cur - 1.0);
    if (ch < bestChange) {
      stall = ch > 0.3*bestChange ? stall + 1 : 0;
      bestChange = ch;
      best = nq;
      c = cur;
      bestCabs = cabs;
    } else {
      ++stall;
    }
    if (ch <= acc || stall >= 2) break;
    nq = next;
    cur = c2;
    cabs = cabs2;
  }
  change = std::isfinite(bestChange) ? bestChange : 1.0;
  cabs = bestCabs;
  return best;
}

}  // namespace

namespace {

// Coefficients of the empirical nmax of spheroids, n = c0 + c1 sqrt(|m| x) + c2 |m| x ln(e) + c3 Re(m) x with x = k r_max and
// e = max(aspect, 1/aspect), fitted (upper 90% quantile) to scans reaching 1e-8 for x <= 4 and x > 4, and blended over 3 < x < 5
constexpr double kSpheroidNmaxLow[4] = {4.29, 3.87, 0.499, -0.417};
constexpr double kSpheroidNmaxHigh[4] = {-11.5, 9.36, 0.27, -0.318};

double spheroid_poly(const double (&c)[4], double x, cdouble m, double e) {
  const double mx = std::abs(m)*x;
  return c[0] + c[1]*std::sqrt(mx) + c[2]*mx*std::log(e) + c[3]*m.real()*x;
}

// Aspect ratio used by the empirical formulas: max(aspect, 1/aspect) for spheroids, length/diameter for nanorods; 0 for other shapes
double empirical_aspect(const Shape& s) {
  if (const auto* sp = dynamic_cast<const Spheroid*>(&s)) return std::max(sp->aspect(), 1.0/sp->aspect());
  if (const auto* r = dynamic_cast<const Nanorod*>(&s)) return r->aspect() >= 1.0 ? r->aspect() : 0.0;
  return 0.0;
}

// Relative error of <Cext> that a nanorod can reach in double precision, an upper (90%) estimate fitted to the scans
double empirical_rod_error(const Nanorod& r, double k, cdouble m) {
  const double x = k*r.r_max();
  return std::pow(10.0, -6.35 + 0.897*std::log(r.aspect()) - 0.511*r.cap_aspect() + 0.976*std::log(std::abs(m)) + 1.91*std::cbrt(x));
}

}  // namespace

int empirical_nmax(const Shape& s, double k, cdouble m) {
  const double x = k*s.r_max();
  if (!(x > 0.0) || !std::isfinite(x) || !std::isfinite(std::abs(m))) return -1;
  double n = 0;
  if (const auto* sp = dynamic_cast<const Spheroid*>(&s)) {
    const double e = std::max(sp->aspect(), 1.0/sp->aspect());
    const double w = std::clamp((x - 3.0)/2.0, 0.0, 1.0);
    n = (1.0 - w)*spheroid_poly(kSpheroidNmaxLow, x, m, e) + w*spheroid_poly(kSpheroidNmaxHigh, x, m, e);
  } else if (const auto* r = dynamic_cast<const Nanorod*>(&s)) {
    // rods stop converging where double precision runs out, which depends mostly on the aspect ratio (median fit)
    if (r->aspect() < 1.0) return -1;
    n = 32.0 - 9.85*std::log(r->aspect()) + 2.21*r->cap_aspect() + 2.86*std::cbrt(x);
  } else {
    return -1;
  }
  if (!std::isfinite(n)) return -1;
  return std::min(std::max(wiscombe_nmax(x), static_cast<int>(std::ceil(n))), kMaxNmax);
}

int empirical_nquad(const Shape& s, int nmax) {
  const double e = empirical_aspect(s);
  if (!(e > 0.0) || nmax < 1) return -1;
  // upper (80%) quantile of the nquad that converged <Cext> to 1e-8 in the spheroid scans
  const double q = 6.37*std::pow(static_cast<double>(nmax), 0.4)*std::pow(e, 0.688);
  return std::min(std::max(nquad_floor(s), static_cast<int>(std::ceil(q))), kMaxNquad);
}

namespace {

// nmax and nquad from the empirical formulas, accepted if <Cext> (azimuthal orders 0 and 1) changes by no more than the target
// from nmax to nmax + 4 and from nquad to 1.5 nquad; the target is maxAcc for spheroids and the larger of maxAcc and the
// reachable error for nanorods. Returns false (the caller then scans) if a formula does not apply or the check fails
// Larger relative change of <Cext> (azimuthal orders 0 and 1) from (N, Q) to (N + 4, Q) and to (N, 1.5 Q); N - 4 or Q/1.5 when the
// larger value is beyond the limits. Infinity if a value is not finite
double check_change(const Params& p, const Options& opts, int N, int Q) {
  Options o = opts;
  o.mvalues = {0, 1};
  o.log = nullptr;
  if (o.delta < 0) o.delta = resolve_delta(p, opts, make_geometry(p.shape, std::max(nquad_floor(*p.shape), 100)));
  const int N2 = N + 4 <= kMaxNmax ? N + 4 : std::max(1, N - 4);
  const int Q2 = static_cast<int>(std::ceil(1.5*Q)) <= kMaxNquad ? static_cast<int>(std::ceil(1.5*Q)) : std::max(1, (2*Q)/3);
  double cabs = 0;
  const double c0 = cext01(p, o, N, Q, cabs);
  const double c1 = N2 != N ? cext01(p, o, N2, Q, cabs) : c0;
  const double c2 = Q2 != Q ? cext01(p, o, N, Q2, cabs) : c0;
  const double e = std::max(std::abs(c1/c0 - 1.0), std::abs(c2/c0 - 1.0));
  return std::isfinite(e) ? e : std::numeric_limits<double>::infinity();
}

bool empirical_estimate(const Params& p, const Options& opts, double acc, int& nmax, int& nquad, double& err) {
  if (p.nmax > 0 || p.nquad > 0) return false;
  const int N = empirical_nmax(*p.shape, p.k, p.m);
  if (N < 1 || N + 4 > kMaxNmax) return false;
  const int Q = empirical_nquad(*p.shape, N);
  if (Q < 1) return false;
  const int Q2 = static_cast<int>(std::ceil(1.5*Q));
  if (Q2 > kMaxNquad) return false;
  const double e = check_change(p, opts, N, Q);
  if (!std::isfinite(e)) return false;
  double tol = acc;
  if (const auto* r = dynamic_cast<const Nanorod*>(p.shape.get())) tol = std::max(acc, empirical_rod_error(*r, p.k, p.m));
  if (e > std::min(tol, kUsableError)) return false;
  nmax = N;
  nquad = Q;
  err = e;
  return true;
}

}  // namespace

namespace {

// Scan of nmax order by order (see scan_nmax), one order per call of step(), so that several scans can advance together
class NmaxScanner {
 public:
  NmaxScanner(const Params& p, const Options& opts, double maxAcc, int extra) : p_(p), extra_(extra) {
    check_params(p, "scan_nmax", false);
    acc_ = std::max(maxAcc, 1e-15);
    o_ = opts;
    o_.mvalues = {0, 1};
    o_.log = nullptr;
    if (o_.delta < 0) o_.delta = resolve_delta(p, opts, make_geometry(p.shape, std::max(nquad_floor(*p.shape), 100)));
    s_.wiscombe = wiscombe_nmax(p.k*p.shape->r_max());
    nq_ = p.nquad > 0 ? p.nquad : nquad_floor(*p.shape);
    last_ = std::min(std::max(s_.wiscombe + 34, 44), kMaxNmax);
    nextCandidate_ = s_.wiscombe;
  }

  // Order that the next step computes
  int next_order() const { return N_; }

  // Computes the next order; false when the scan has ended by itself (then no further step is allowed)
  bool step() {
    if (N_ > last_) return false;
    const int N = N_++;
    double c = 0, ch = 0, cabs = 0;
    if (p_.nquad > 0) {
      c = cext01(p_, o_, N, nq_, cabs);
    } else {
      nq_ = converge_nquad(p_, o_, N, nq_, acc_, c, ch, cabs);
    }
    // loss of precision: nquad no longer converges (a negative <Cabs> is no sign of it: truncation alone gives one just above the
    // Wiscombe value); this order is discarded and the remaining candidates are judged on the orders before it
    if (N > s_.wiscombe && (ch > 1e-2 || !std::isfinite(c))) {
      s_.stopped_by_precision = true;
      for (int n = nextCandidate_; n <= N - 3; ++n) bestErr_ = std::min(bestErr_, add(n, N - 1));
      return false;
    }
    C_.push_back(c);
    S_.push_back(ch);
    Q_.push_back(nq_);
    const int n = N - 4;
    if (n >= s_.wiscombe) {
      const double e = add(n, N);
      nextCandidate_ = n + 1;
      if (e < bestErr_) {
        bestErr_ = e;
        bestN_ = n;
        worse_ = 0;
      } else if (++worse_ >= 12) {
        return false;  // slowly converging rods can improve again after several orders, so stop only after twelve without improvement
      }
      if (bestErr_ <= acc_ && n >= bestN_ + extra_) return false;
    }
    return N_ <= last_;
  }

  // The scan with the entries computed so far
  NmaxScan finish() {
    // the smallest nmax within a factor 2 of the smallest error (or reaching maxAcc): larger nmax and nquad cost more for little gain
    const double tol = std::max(acc_, 2.0*bestErr_);
    s_.best = -1;
    for (std::size_t i = 0; i < s_.nmax.size(); ++i)
      if (s_.err[i] <= tol) {
        s_.best = static_cast<int>(i);
        break;
      }
    return s_;
  }

 private:
  // entry for order n from the orders after it up to `upto` (at least two): the largest change of <Cext> over those orders and the
  // remaining change with nquad
  double add(int n, int upto) {
    const std::size_t sn = static_cast<std::size_t>(n);
    double e = S_[sn];
    for (int k = n + 1; k <= upto; ++k) e = std::max(e, std::abs(C_[static_cast<std::size_t>(k)]/C_[sn] - 1.0));
    if (!std::isfinite(e)) e = std::numeric_limits<double>::infinity();
    s_.nmax.push_back(n);
    s_.nquad.push_back(Q_[sn]);
    s_.cext.push_back(C_[sn]);
    s_.err.push_back(e);
    return e;
  }

  Params p_;
  Options o_;
  int extra_;
  double acc_ = 0;
  NmaxScan s_;
  // <Cext>, its change with nquad and nquad for each order (index 0 unused)
  std::vector<double> C_{0.0}, S_{0.0};
  std::vector<int> Q_{0};
  int N_ = 1, last_ = 0, nq_ = 0, nextCandidate_ = 0, bestN_ = -1, worse_ = 0;
  double bestErr_ = std::numeric_limits<double>::infinity();
};

}  // namespace

NmaxScan scan_nmax(const Params& p, const Options& opts, double maxAcc, int extra) {
  // a given nmax: only nquad is converged
  if (p.nmax > 0) {
    check_params(p, "scan_nmax", false);
    Options o = opts;
    o.mvalues = {0, 1};
    o.log = nullptr;
    if (o.delta < 0) o.delta = resolve_delta(p, opts, make_geometry(p.shape, std::max(nquad_floor(*p.shape), 100)));
    NmaxScan s;
    s.wiscombe = wiscombe_nmax(p.k*p.shape->r_max());
    double c = 0, ch = 0, cabs = 0;
    const int nq = p.nquad > 0 ? p.nquad : converge_nquad(p, o, p.nmax, nquad_floor(*p.shape), std::max(maxAcc, 1e-15), c, ch, cabs);
    if (p.nquad > 0) c = cext01(p, o, p.nmax, nq, cabs);
    s.nmax = {p.nmax};
    s.nquad = {nq};
    s.cext = {c};
    s.err = {p.nquad > 0 ? 0.0 : ch};
    s.best = 0;
    return s;
  }
  // nmax order by order, nquad converged at each order and never decreasing; the error at order n is the largest change of <Cext>
  // over orders n+1..n+4 and the remaining change with nquad; orders below the Wiscombe value are never accepted
  NmaxScanner scanner(p, opts, maxAcc, extra);
  while (scanner.step()) {
  }
  return scanner.finish();
}

int estimate_nmax(const Params& p_in, const Options& opts, double maxAcc, double* err) {
  // nmax at the given nquad (or with nquad converged when p.nquad <= 0)
  Params p = p_in;
  p.nmax = 0;
  const NmaxScan s = scan_nmax(p, opts, maxAcc);
  if (s.best < 0) return -1;
  if (err) *err = s.err[static_cast<std::size_t>(s.best)];
  return s.nmax[static_cast<std::size_t>(s.best)];
}

int estimate_nquad(const Params& p_in, const Options& opts, double maxAcc, double* err) {
  // nquad at the given nmax
  if (p_in.nmax < 1) throw std::invalid_argument("estimate_nquad: nmax must be >= 1");
  Params p = p_in;
  p.nquad = 0;
  const NmaxScan s = scan_nmax(p, opts, maxAcc);
  if (err) *err = s.err[0];
  return s.nquad[0];
}

bool estimate_nmax_nquad(const Params& p_in, const Options& opts, double maxAcc, int& nmax, int& nquad, double* err) {
  // nmax given (> 0): only nquad; nquad given (> 0): only nmax; otherwise both, from the empirical formulas when their check passes
  if (p_in.nmax <= 0 && p_in.nquad <= 0) {
    check_params(p_in, "estimate_nmax_nquad", false);
    double e = 0;
    if (empirical_estimate(p_in, opts, std::max(maxAcc, 1e-15), nmax, nquad, e)) {
      if (err) *err = e;
      return true;
    }
  }
  const NmaxScan s = scan_nmax(p_in, opts, maxAcc);
  if (s.best < 0) return false;
  const std::size_t b = static_cast<std::size_t>(s.best);
  if (err) *err = s.err[b];
  if (s.err[b] > kUsableError) return false;
  nmax = s.nmax[b];
  nquad = s.nquad[b];
  return true;
}

double estimate_error(const Params& p, const Options& opts, int* wiscombe) {
  check_params(p, "estimate_error", true);
  if (p.nquad < 1) throw std::invalid_argument("estimate_error: nquad must be >= 1");
  if (wiscombe) *wiscombe = wiscombe_nmax(p.k*p.shape->r_max());
  return check_change(p, opts, p.nmax, p.nquad);
}

std::vector<std::size_t> estimation_wavelengths(const SpectrumParams& sp) {
  // shortest and longest wavelengths, the middle one, and the largest k |m|
  const std::size_t L = sp.lambda.size();
  std::vector<std::size_t> idx;
  if (L == 0) return idx;
  std::size_t lo = 0, hi = 0, km = 0;
  for (std::size_t i = 1; i < L; ++i) {
    if (sp.lambda[i] < sp.lambda[lo]) lo = i;
    if (sp.lambda[i] > sp.lambda[hi]) hi = i;
    if (sp.k[i]*std::abs(sp.m[i]) > sp.k[km]*std::abs(sp.m[km])) km = i;
  }
  std::vector<std::size_t> order(L);
  for (std::size_t i = 0; i < L; ++i) order[i] = i;
  std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return sp.lambda[a] < sp.lambda[b]; });
  for (std::size_t i : {lo, hi, order[L/2], km})
    if (std::find(idx.begin(), idx.end(), i) == idx.end()) idx.push_back(i);
  return idx;
}

namespace {

// Rethrows the error of one wavelength with the wavelength in its message, keeping argument errors apart
[[noreturn]] void rethrow_at(const std::exception_ptr& e, double lambda) {
  std::ostringstream os;
  os << "at lambda = " << lambda << ": ";
  try {
    std::rethrow_exception(e);
  } catch (const std::bad_alloc&) {
    throw;
  } catch (const std::invalid_argument& x) {
    throw std::invalid_argument(os.str() + x.what());
  } catch (const std::exception& x) {
    throw std::runtime_error(os.str() + x.what());
  }
}

// Checks every wavelength of a spectrum before the long calculation
void check_spectrum(const SpectrumParams& sp, const char* caller) {
  const std::size_t L = sp.lambda.size();
  if (!sp.shape) throw std::invalid_argument(std::string(caller) + ": no shape");
  if (sp.k.size() != L || sp.m.size() != L || L == 0)
    throw std::invalid_argument(std::string(caller) + ": lambda, k and m must have equal, nonzero length");
  for (std::size_t i = 0; i < L; ++i) {
    Params p;
    p.shape = sp.shape;
    p.k = sp.k[i];
    p.m = sp.m[i];
    p.nmax = sp.nmax;
    p.nquad = sp.nquad;
    try {
      check_params(p, caller, false);
    } catch (...) {
      rethrow_at(std::current_exception(), sp.lambda[i]);
    }
  }
}

}  // namespace

bool estimate_nmax_nquad_spectrum(const SpectrumParams& sp, const Options& opts, double maxAcc, int& nmax, int& nquad, double* err,
                                  std::string* note) {
  // one nmax for every wavelength: the scans at a few wavelengths are combined, and the nmax with the smallest worst-case error
  // (the first that reaches maxAcc everywhere) is chosen; nquad is the largest needed at that nmax
  check_spectrum(sp, "estimate_nmax_nquad_spectrum");
  const double acc = std::max(maxAcc, 1e-15);
  const std::vector<std::size_t> idx = estimation_wavelengths(sp);
  const int W = static_cast<int>(idx.size());
  std::vector<NmaxScan> scans(static_cast<std::size_t>(W));
  std::vector<std::exception_ptr> errors(static_cast<std::size_t>(W));
  if (sp.nmax <= 0 && sp.nquad <= 0) {
    // the empirical formulas at the estimation wavelengths; if every check passes, the largest nmax and nquad are used
    std::vector<int> en(static_cast<std::size_t>(W), -1), eq(static_cast<std::size_t>(W), -1);
    std::vector<double> ee(static_cast<std::size_t>(W), 0.0);
    std::vector<char> pass(static_cast<std::size_t>(W), 0);
#ifdef THEBES_HAVE_OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(thread_count())
#endif
    for (int w = 0; w < W; ++w) {
      const std::size_t sw = static_cast<std::size_t>(w);
      Params p;
      p.shape = sp.shape;
      p.k = sp.k[idx[sw]];
      p.m = sp.m[idx[sw]];
      try {
        pass[sw] = empirical_estimate(p, opts, acc, en[sw], eq[sw], ee[sw]) ? 1 : 0;
      } catch (...) {
        pass[sw] = 0;  // the scans below report the error, if it persists
      }
    }
    if (std::all_of(pass.begin(), pass.end(), [](char c) { return c != 0; })) {
      nmax = *std::max_element(en.begin(), en.end());
      nquad = *std::max_element(eq.begin(), eq.end());
      if (err) *err = *std::max_element(ee.begin(), ee.end());
      if (note) note->clear();
      return true;
    }
  }
  auto params_at = [&](int w) {
    Params p;
    p.shape = sp.shape;
    p.k = sp.k[idx[static_cast<std::size_t>(w)]];
    p.m = sp.m[idx[static_cast<std::size_t>(w)]];
    p.nmax = std::max(0, sp.nmax);
    p.nquad = std::max(0, sp.nquad);
    return p;
  };
  if (sp.nmax > 0) {
    // a given nmax: nquad only
#ifdef THEBES_HAVE_OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(thread_count())
#endif
    for (int w = 0; w < W; ++w) {
      try {
        scans[static_cast<std::size_t>(w)] = scan_nmax(params_at(w), opts, acc, 8);
      } catch (...) {
        errors[static_cast<std::size_t>(w)] = std::current_exception();
      }
    }
  } else {
    // The scans advance together, one order at a time. Only orders present in every usable scan can be chosen, so when a scan ends
    // by itself with a usable result, the others need no order beyond its last candidate + 4 (the orders that the error of that
    // candidate uses). This gives the same choice as complete scans, at a fraction of the cost when one wavelength converges early
    // and the others would go on to large nmax and nquad (nanorods)
    std::vector<std::unique_ptr<NmaxScanner>> scanners(static_cast<std::size_t>(W));
    for (int w = 0; w < W; ++w) {
      try {
        scanners[static_cast<std::size_t>(w)] = std::make_unique<NmaxScanner>(params_at(w), opts, acc, 8);
      } catch (...) {
        errors[static_cast<std::size_t>(w)] = std::current_exception();
      }
    }
    std::vector<char> active(static_cast<std::size_t>(W)), ended(static_cast<std::size_t>(W), 0);
    for (int w = 0; w < W; ++w) active[static_cast<std::size_t>(w)] = scanners[static_cast<std::size_t>(w)] != nullptr;
    int cap = std::numeric_limits<int>::max();
    for (;;) {
      std::vector<int> run;
      for (int w = 0; w < W; ++w) {
        const std::size_t sw = static_cast<std::size_t>(w);
        if (!active[sw]) continue;
        if (scanners[sw]->next_order() > cap) {
          active[sw] = 0;  // no order beyond the cap can be chosen
        } else {
          run.push_back(w);
        }
      }
      if (run.empty()) break;
      const int R = static_cast<int>(run.size());
#ifdef THEBES_HAVE_OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(thread_count())
#endif
      for (int r = 0; r < R; ++r) {
        const std::size_t sw = static_cast<std::size_t>(run[static_cast<std::size_t>(r)]);
        try {
          if (!scanners[sw]->step()) {
            active[sw] = 0;
            ended[sw] = 1;
          }
        } catch (...) {
          errors[sw] = std::current_exception();
          active[sw] = 0;
        }
      }
      for (int w : run) {
        const std::size_t sw = static_cast<std::size_t>(w);
        if (!ended[sw] || errors[sw]) continue;
        ended[sw] = 0;
        const NmaxScan s = scanners[sw]->finish();
        if (s.best >= 0 && s.err[static_cast<std::size_t>(s.best)] <= kUsableError) cap = std::min(cap, s.nmax.back() + 4);
      }
    }
    for (int w = 0; w < W; ++w)
      if (scanners[static_cast<std::size_t>(w)]) scans[static_cast<std::size_t>(w)] = scanners[static_cast<std::size_t>(w)]->finish();
  }
  for (int w = 0; w < W; ++w)
    if (errors[static_cast<std::size_t>(w)]) rethrow_at(errors[static_cast<std::size_t>(w)], sp.lambda[idx[static_cast<std::size_t>(w)]]);
  std::ostringstream os;
  std::vector<int> usable;
  for (int w = 0; w < W; ++w) {
    const NmaxScan& sw = scans[static_cast<std::size_t>(w)];
    if (sw.best >= 0 && sw.err[static_cast<std::size_t>(sw.best)] <= kUsableError) {
      usable.push_back(w);
    } else {
      os << "no nmax converges at lambda = " << sp.lambda[idx[static_cast<std::size_t>(w)]] << " (beyond double precision); ";
    }
  }
  if (usable.empty()) {
    if (note) *note = os.str();
    return false;
  }
  // candidate nmax present in every usable scan
  int nlo = 0, nhi = 1 << 30;
  for (int w : usable) {
    const NmaxScan& s = scans[static_cast<std::size_t>(w)];
    nlo = std::max(nlo, s.nmax.front());
    nhi = std::min(nhi, s.nmax.back());
  }
  // worst error over the wavelengths for each common nmax; the smallest nmax within a factor 2 of the best (or reaching maxAcc)
  int bestN = -1, bestQ = 0;
  double bestE = std::numeric_limits<double>::infinity();
  std::vector<double> worst;
  std::vector<int> quad;
  for (int n = nlo; n <= nhi; ++n) {
    double e = 0;
    int q = 0;
    for (int w : usable) {
      const NmaxScan& s = scans[static_cast<std::size_t>(w)];
      const std::size_t i = static_cast<std::size_t>(n - s.nmax.front());
      e = std::max(e, s.err[i]);
      q = std::max(q, s.nquad[i]);
    }
    worst.push_back(e);
    quad.push_back(q);
    bestE = std::min(bestE, e);
  }
  const double tol = std::max(acc, 2.0*bestE);
  for (std::size_t i = 0; i < worst.size(); ++i)
    if (worst[i] <= tol) {
      bestN = nlo + static_cast<int>(i);
      bestE = worst[i];
      bestQ = quad[i];
      break;
    }
  if (bestN < 0) {
    // no common order: the largest of the individual choices, with the largest nquad
    for (int w : usable) {
      const NmaxScan& s = scans[static_cast<std::size_t>(w)];
      const std::size_t b = static_cast<std::size_t>(s.best);
      if (s.nmax[b] > bestN) bestN = s.nmax[b];
      bestQ = std::max(bestQ, s.nquad[b]);
      bestE = std::max(bestE == std::numeric_limits<double>::infinity() ? 0.0 : bestE, s.err[b]);
    }
    os << "the wavelengths need different nmax; the largest is used and the error is that of each wavelength at its own nmax; ";
  }
  nmax = bestN;
  nquad = bestQ;
  if (err) *err = bestE;
  if (note) *note = os.str();
  return true;
}

double estimate_error_spectrum(const SpectrumParams& sp, const Options& opts, int* wiscombe) {
  check_spectrum(sp, "estimate_error_spectrum");
  if (sp.nmax < 1 || sp.nquad < 1) throw std::invalid_argument("estimate_error_spectrum: nmax and nquad must be >= 1");
  const std::vector<std::size_t> idx = estimation_wavelengths(sp);
  const int W = static_cast<int>(idx.size());
  std::vector<double> e(static_cast<std::size_t>(W), 0.0);
  std::vector<std::exception_ptr> errors(static_cast<std::size_t>(W));
#ifdef THEBES_HAVE_OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(thread_count())
#endif
  for (int w = 0; w < W; ++w) {
    const std::size_t sw = static_cast<std::size_t>(w);
    Params p;
    p.shape = sp.shape;
    p.k = sp.k[idx[sw]];
    p.m = sp.m[idx[sw]];
    p.nmax = sp.nmax;
    p.nquad = sp.nquad;
    try {
      e[sw] = check_change(p, opts, p.nmax, p.nquad);
    } catch (...) {
      errors[sw] = std::current_exception();
    }
  }
  for (int w = 0; w < W; ++w)
    if (errors[static_cast<std::size_t>(w)]) rethrow_at(errors[static_cast<std::size_t>(w)], sp.lambda[idx[static_cast<std::size_t>(w)]]);
  if (wiscombe) {
    *wiscombe = 0;
    for (std::size_t i : idx) *wiscombe = std::max(*wiscombe, wiscombe_nmax(sp.k[i]*sp.shape->r_max()));
  }
  return *std::max_element(e.begin(), e.end());
}

FixedResult solve_fixed(const Params& p, const IncidentParams& inc, const Options& opts, const Geometry* geom) {
  FixedResult r;
  SolveTResult t = solve_t(p, opts, geom);
  r.coeffs = field_coefficients(p.nmax, t.tr, inc);
  r.fixed = fixed_cross_sections(p.k, r.coeffs, p.shape->r_volume_equivalent());
  r.oa = t.oa;
  r.tr = std::move(t.tr);
  r.delta = t.delta;
  r.nq = t.nq;
  r.nb = t.nb;
  return r;
}

SurfaceFieldResult solve_surface_field(const Params& p, const IncidentParams& inc, int nquad_field, Options opts) {
  opts.get_r = true;
  SurfaceFieldResult r;
  r.fixed = solve_fixed(p, inc, opts);
  r.field = surface_field(r.fixed.coeffs, p.k, p.m, p.shape, nquad_field);
  return r;
}

FixedResult solve_fixed(const Params& p, const Incidence& inc, const Options& opts, const Geometry* geom) {
  return solve_fixed(p, make_incident(inc, p.nmax), opts, geom);
}

SurfaceFieldResult solve_surface_field(const Params& p, const Incidence& inc, int nquad_field, Options opts) {
  return solve_surface_field(p, make_incident(inc, p.nmax), nquad_field, std::move(opts));
}

SpectrumParams SpectrumParams::from_index(ShapePtr shape, const std::vector<double>& lambda, const std::vector<cdouble>& n, double n_host,
                                          int nmax, int nquad) {
  if (lambda.size() != n.size()) throw std::invalid_argument("SpectrumParams::from_index: lambda and n sizes differ");
  if (!(n_host > 0.0) || !std::isfinite(n_host)) throw std::invalid_argument("SpectrumParams::from_index: n_host must be positive and finite");
  for (std::size_t i = 0; i < lambda.size(); ++i) {
    if (!(lambda[i] > 0.0) || !std::isfinite(lambda[i]))
      throw std::invalid_argument("SpectrumParams::from_index: wavelengths must be positive and finite (lambda = " + std::to_string(lambda[i]) +
                                  ")");
    if (!std::isfinite(n[i].real()) || !std::isfinite(n[i].imag()))
      throw std::invalid_argument("SpectrumParams::from_index: refractive index not finite at lambda = " + std::to_string(lambda[i]));
  }
  SpectrumParams sp;
  sp.shape = std::move(shape);
  sp.lambda = lambda;
  sp.nmax = nmax;
  sp.nquad = nquad;
  for (std::size_t i = 0; i < lambda.size(); ++i) {
    sp.k.push_back(2.0*pi*n_host/lambda[i]);
    sp.m.push_back(n[i]/n_host);
  }
  return sp;
}

namespace {

enum class SpectrumKind { T, Fixed, Surface, Oriented };

// Relative accuracy of Cext used to choose nmax and nquad automatically
constexpr double kAutoAccuracy = 1e-8;

SpectrumResult run_spectrum(const SpectrumParams& sp_in, const Incidence* inc, int nquad_field, const Options& opts_in, SpectrumKind kind,
                            const Orientation* orient = nullptr, const Stokes* stokes = nullptr) {
  check_spectrum(sp_in, "spectrum");
  const std::size_t L = sp_in.lambda.size();
  SpectrumParams sp = sp_in;
  double autoErr = 0.0;
  if (sp.nmax <= 0 || sp.nquad <= 0) {
    // nmax and/or nquad <= 0: one value for every wavelength, from scans at a few wavelengths across the range; a given value is kept
    int N = 0, nT = 0;
    std::string note;
    if (!estimate_nmax_nquad_spectrum(sp, opts_in, kAutoAccuracy, N, nT, &autoErr, &note))
      throw std::runtime_error("spectrum: nmax and nquad could not be estimated: " + note + "set them manually");
    sp.nmax = N;
    sp.nquad = nT;
    std::ostringstream os;
    os << "spectrum: nmax = " << sp.nmax << ", nquad = " << sp.nquad << " (estimated relative error of Cext " << autoErr << ")";
    if (!note.empty()) os << "; " << note;
    if (autoErr > kAutoAccuracy) os << "; the requested accuracy " << kAutoAccuracy << " is beyond double precision for this particle";
    say(opts_in, os.str());
  }
  Options opts = opts_in;
  if (kind == SpectrumKind::Surface) opts.get_r = true;
  const Geometry geom = make_geometry(sp.shape, sp.nquad);
  const BesselProductMode mode = product_mode(opts, *sp.shape);
  SpectrumResult res;
  res.lambda = sp.lambda;
  res.nmax = sp.nmax;
  res.nquad = sp.nquad;
  res.auto_error = autoErr;
  // delta from the wavelength with the largest k |m|
  int delta = opts.delta;
  if (delta < 0) {
    std::size_t imax = 0;
    for (std::size_t i = 1; i < L; ++i)
      if (sp.k[i]*std::abs(sp.m[i]) > sp.k[imax]*std::abs(sp.m[imax])) imax = i;
    double e = 0;
    delta = estimate_delta(geom, sp.k[imax], sp.m[imax], 80, &e, mode);
    if (delta < 0) throw std::runtime_error("spectrum: delta could not be found; choose delta manually");
  }
  const int nq = sp.nmax + delta;
  int nb = 0;
  try {
    nb = bessel_orders(mode, nq, opts.nb, geom, sp.k, sp.m);
  } catch (...) {
    // the Bessel products are bounded at the largest k, the shortest wavelength
    rethrow_at(std::current_exception(), sp.lambda[static_cast<std::size_t>(std::max_element(sp.k.begin(), sp.k.end()) - sp.k.begin())]);
  }
  res.delta = delta;
  res.nq = nq;
  res.nb = nb;
  std::vector<int> mvalues = opts.mvalues;
  if (mvalues.empty())
    for (int mu = 0; mu <= sp.nmax; ++mu) mvalues.push_back(mu);
  // the incidence is rebuilt for the nmax in use, which may have been chosen automatically
  IncidentParams incn;
  if (inc) incn = make_incident(*inc, sp.nmax);
  IncidentCoefficients incc;
  if (inc) incc = incident_coefficients(sp.nmax, incn);
  res.oa.resize(L);
  if (kind == SpectrumKind::Oriented) res.oriented.resize(L);
  if (kind == SpectrumKind::Fixed || kind == SpectrumKind::Surface) {
    res.fixed.resize(L);
    res.coeffs.resize(L);
  }
  if (kind == SpectrumKind::Surface) res.fields.resize(L);
  std::vector<std::exception_ptr> errors(L);
  const int nL = static_cast<int>(L);
#ifdef THEBES_HAVE_OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(thread_count())
#endif
  for (int il = 0; il < nL; ++il) {
    try {
      const TRList tr = t_matrix(geom, sp.k[il], sp.m[il], sp.nmax, nq, nb, mvalues, mode, opts.get_r, opts.symmetric_t);
      res.oa[il] = average_cross_sections(sp.k[il], tr, geom.r_v);
      if (kind == SpectrumKind::Oriented) res.oriented[il] = oriented_cross_sections(sp.k[il], sp.nmax, tr, *orient, *stokes, geom.r_v);
      if (kind == SpectrumKind::Fixed || kind == SpectrumKind::Surface) {
        res.coeffs[il] = field_coefficients(sp.nmax, tr, incn, &incc);
        res.fixed[il] = fixed_cross_sections(sp.k[il], res.coeffs[il], geom.r_v);
      }
      if (kind == SpectrumKind::Surface) {
        res.fields[il] = surface_field(res.coeffs[il], sp.k[il], sp.m[il], sp.shape, nquad_field);
      }
    } catch (...) {
      errors[il] = std::current_exception();
    }
  }
  for (std::size_t il = 0; il < L; ++il)
    if (errors[il]) rethrow_at(errors[il], sp.lambda[il]);
  return res;
}

}  // namespace

SpectrumResult solve_t_spectrum(const SpectrumParams& sp, const Options& opts) {
  return run_spectrum(sp, nullptr, 0, opts, SpectrumKind::T);
}

SpectrumResult solve_fixed_spectrum(const SpectrumParams& sp, const Incidence& inc, const Options& opts) {
  return run_spectrum(sp, &inc, 0, opts, SpectrumKind::Fixed);
}

SpectrumResult solve_surface_field_spectrum(const SpectrumParams& sp, const Incidence& inc, int nquad_field, const Options& opts) {
  return run_spectrum(sp, &inc, nquad_field, opts, SpectrumKind::Surface);
}

SpectrumResult solve_oriented_spectrum(const SpectrumParams& sp, const Orientation& orient, const Stokes& stokes, const Options& opts) {
  // Checks the arguments before the long calculation
  (void)orientation_samples(orient);
  if (!(stokes.I > 0.0)) throw std::invalid_argument("solve_oriented_spectrum: the Stokes intensity I must be positive");
  if (!opts.mvalues.empty()) throw std::invalid_argument("solve_oriented_spectrum: oriented particles need every m, leave mvalues empty");
  return run_spectrum(sp, nullptr, 0, opts, SpectrumKind::Oriented, &orient, &stokes);
}

}  // namespace thebes
