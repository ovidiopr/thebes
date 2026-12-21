#include "thebes/thebes_c.h"

#include <cmath>
#include <cstddef>
#include <cstring>
#include <limits>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>

#include "thebes/angular.hpp"
#include "thebes/cross_sections.hpp"
#include "thebes/field_coeffs.hpp"
#include "thebes/fields.hpp"
#include "thebes/incident.hpp"
#include "thebes/materials.hpp"
#include "thebes/orientation.hpp"
#include "thebes/parallel.hpp"
#include "thebes/scattering_matrix.hpp"
#include "thebes/solve.hpp"
#include "thebes/version.hpp"

using namespace thebes;

static_assert(THEBES_MAX_NMAX == kMaxNmax && THEBES_MAX_NQUAD == kMaxNquad, "limits of thebes_c.h and solve.hpp differ");
static_assert(sizeof(int32_t) == sizeof(int), "the C API passes int32_t arrays to int code");

struct thebes_shape {
  ShapePtr shape;
};

struct thebes_tmatrix {
  ShapePtr shape;
  double k = 0.0;
  cdouble m;
  int nmax = 0;
  int nquad = 0;
  SolveTResult r;
};

namespace {

thread_local std::string g_error;
// g_log_mutex guards the callback pointer; g_call_mutex serializes the calls, and is recursive so that a callback may run THEBES
// functions that log; the callback runs without g_log_mutex, so it may call thebes_set_log
std::mutex g_log_mutex;
std::recursive_mutex g_call_mutex;
thebes_log_fn g_log = nullptr;
void* g_log_user = nullptr;

void log_message(const std::string& m) {
  thebes_log_fn fn;
  void* user;
  {
    std::lock_guard<std::mutex> lock(g_log_mutex);
    fn = g_log;
    user = g_log_user;
  }
  if (!fn) return;
  std::lock_guard<std::recursive_mutex> call(g_call_mutex);
  fn(m.c_str(), user);
}

// Argument error carrying its own code
struct ArgError : std::invalid_argument {
  using std::invalid_argument::invalid_argument;
};
struct StateError : std::logic_error {
  using std::logic_error::logic_error;
};

template <class F>
int32_t guarded(F&& f) {
  g_error.clear();
  try {
    f();
    return THEBES_OK;
  } catch (const ArgError& e) {
    g_error = e.what();
    return THEBES_E_ARGUMENT;
  } catch (const StateError& e) {
    g_error = e.what();
    return THEBES_E_STATE;
  } catch (const std::invalid_argument& e) {
    g_error = e.what();
    return THEBES_E_ARGUMENT;
  } catch (const std::exception& e) {
    g_error = e.what();
    return THEBES_E_COMPUTE;
  } catch (...) {
    g_error = "unknown exception";
    return THEBES_E_INTERNAL;
  }
}

void need(bool ok, const char* msg) {
  if (!ok) throw ArgError(msg);
}

// A structure with a leading size field: at least the size this library knows, and any larger part (fields of a newer version)
// zero, so that it asks for nothing this library cannot do; 256 bytes bound what is read from a size that was never set
template <class S>
void check_size(const S* s, const char* name) {
  const std::string n(name);
  if (s->size < static_cast<int32_t>(sizeof(S)) || s->size > 256)
    throw ArgError(n + ".size is not set: fill the structure with " + n + "_default first");
  const unsigned char* bytes = reinterpret_cast<const unsigned char*>(s);
  for (int32_t i = static_cast<int32_t>(sizeof(S)); i < s->size; ++i)
    if (bytes[i] != 0) throw ArgError(n + " has fields that this version of the library does not know; update the library");
}

Options to_options(const thebes_options* o) {
  Options r;
  if (o) {
    check_size(o, "thebes_options");
    r.get_r = o->get_r != 0;
    r.delta = o->delta;
    r.nb = o->nb;
    r.symmetric_t = o->symmetric_t != 0;
    need(o->algorithm >= 0 && o->algorithm <= 2, "invalid algorithm");
    r.algorithm = o->algorithm == THEBES_ALGO_SPHEROID ? Algorithm::Spheroid
                  : o->algorithm == THEBES_ALGO_GENERIC ? Algorithm::Generic
                                                          : Algorithm::Auto;
  }
  r.log = log_message;
  return r;
}

void put(double* p, double v) {
  if (p) *p = v;
}

FieldCoefficients coeffs_for(const thebes_tmatrix* t, const IncidentParams& inc) { return field_coefficients(t->nmax, t->r.tr, inc); }

// Lab-frame incidence; NULL is the default (wave along the axis, E along x)
Incidence to_incidence(const thebes_incidence* inc) {
  Incidence r;
  if (inc) {
    check_size(inc, "thebes_incidence");
    if (!std::isfinite(inc->beta) || !std::isfinite(inc->alpha) || !std::isfinite(inc->psi))
      throw std::invalid_argument("the incidence angles must be finite");
    r.beta = inc->beta;
    r.alpha = inc->alpha;
    r.psi = inc->psi;
  }
  return r;
}

void put_q(double* q, const CrossSections& c) {
  q[THEBES_QEXT] = c.Qext;
  q[THEBES_QSCA] = c.Qsca;
  q[THEBES_QABS] = c.Qabs;
  q[THEBES_ALBEDO] = c.Albedo;
  q[THEBES_CEXT] = c.Cext;
  q[THEBES_CSCA] = c.Csca;
  q[THEBES_CABS] = c.Cabs;
}

void put_field(double* out, const SurfaceField& f) {
  out[THEBES_E2] = f.E2;
  out[THEBES_E2PERP] = f.E2perp;
  out[THEBES_E2PAR] = f.E2par;
  out[THEBES_EABS] = f.Eabs;
  out[THEBES_E4] = f.E4;
}

bool has_r(const thebes_tmatrix* t) { return !t->r.tr.empty() && t->r.tr.front().has_r; }

void put_complex(double* out, const VectorXcd& v) {
  for (Eigen::Index i = 0; i < v.size(); ++i) {
    out[2*i] = v(i).real();
    out[2*i + 1] = v(i).imag();
  }
}

Orientation to_orientation(const thebes_orientation* o) {
  need(o != nullptr, "NULL orientation");
  check_size(o, "thebes_orientation");
  Orientation r;
  r.beta = o->beta;
  r.alpha = o->alpha;
  r.spread = o->spread;
  if (o->n_gamma > 0) r.n_gamma = o->n_gamma;
  if (o->n_psi > 0) r.n_psi = o->n_psi;
  return r;
}

Stokes to_stokes(const double* s) {
  need(s != nullptr, "NULL Stokes vector");
  Stokes r;
  r.I = s[0];
  r.Q = s[1];
  r.U = s[2];
  r.V = s[3];
  need(r.I > 0 && r.Q*r.Q + r.U*r.U + r.V*r.V <= r.I*r.I*(1.0 + 1e-12), "the Stokes vector needs I > 0 and Q^2 + U^2 + V^2 <= I^2");
  return r;
}

}  // namespace

extern "C" {

const char* THEBES_CALL thebes_version(void) {
  return version();
}

int32_t THEBES_CALL thebes_abi_version(void) { return abi_version(); }

const char* THEBES_CALL thebes_last_error(void) { return g_error.c_str(); }

void THEBES_CALL thebes_set_log(thebes_log_fn fn, void* user) {
  std::lock_guard<std::mutex> lock(g_log_mutex);
  g_log = fn;
  g_log_user = user;
}

void THEBES_CALL thebes_set_num_threads(int32_t n) { set_num_threads(n); }

void THEBES_CALL thebes_options_default(thebes_options* opts) {
  if (!opts) return;
  std::memset(opts, 0, sizeof(*opts));
  opts->size = static_cast<int32_t>(sizeof(*opts));
  opts->get_r = 0;
  opts->delta = 0;
  opts->nb = 0;
  opts->symmetric_t = 0;
  opts->algorithm = THEBES_ALGO_AUTO;
}

void THEBES_CALL thebes_incidence_default(thebes_incidence* inc) {
  if (!inc) return;
  std::memset(inc, 0, sizeof(*inc));
  inc->size = static_cast<int32_t>(sizeof(*inc));
}

void THEBES_CALL thebes_orientation_default(thebes_orientation* orient) {
  if (!orient) return;
  std::memset(orient, 0, sizeof(*orient));
  orient->size = static_cast<int32_t>(sizeof(*orient));
}

int32_t THEBES_CALL thebes_spheroid_new(double diameter, double length, thebes_shape** out) {
  return guarded([&] {
    need(out != nullptr, "NULL output pointer");
    *out = new thebes_shape{std::make_shared<Spheroid>(diameter, length)};
  });
}

int32_t THEBES_CALL thebes_spheroid_new_rev(double r_v, double aspect, thebes_shape** out) {
  return guarded([&] {
    need(out != nullptr, "NULL output pointer");
    *out = new thebes_shape{std::make_shared<Spheroid>(Spheroid::from_rev(r_v, aspect))};
  });
}

int32_t THEBES_CALL thebes_nanorod_new(double diameter, double length, double cap_height, thebes_shape** out) {
  return guarded([&] {
    need(out != nullptr, "NULL output pointer");
    *out = new thebes_shape{std::make_shared<Nanorod>(diameter, length, cap_height)};
  });
}

int32_t THEBES_CALL thebes_nanorod_new_rev(double r_v, double aspect, double cap_aspect, thebes_shape** out) {
  return guarded([&] {
    need(out != nullptr, "NULL output pointer");
    *out = new thebes_shape{std::make_shared<Nanorod>(Nanorod::from_rev(r_v, aspect, cap_aspect))};
  });
}

int32_t THEBES_CALL thebes_chebyshev_new(double r0, double eps, int32_t n, thebes_shape** out) {
  return guarded([&] {
    need(out != nullptr, "NULL output pointer");
    *out = new thebes_shape{std::make_shared<Chebyshev>(r0, eps, n)};
  });
}

int32_t THEBES_CALL thebes_chebyshev_new_rev(double r_v, double eps, int32_t n, thebes_shape** out) {
  return guarded([&] {
    need(out && r_v > 0, "Chebyshev particle needs r_v > 0 and an output pointer");
    *out = new thebes_shape{std::make_shared<Chebyshev>(Chebyshev::from_rev(r_v, eps, n))};
  });
}

void THEBES_CALL thebes_shape_free(thebes_shape* shape) { delete shape; }

int32_t THEBES_CALL thebes_shape_info(const thebes_shape* shape, double* volume, double* surface, double* r_min, double* r_max,
                                      double* r_v) {
  return guarded([&] {
    need(shape, "NULL shape");
    put(volume, shape->shape->volume());
    put(surface, shape->shape->surface_area());
    put(r_min, shape->shape->r_min());
    put(r_max, shape->shape->r_max());
    put(r_v, shape->shape->r_volume_equivalent());
  });
}

int32_t THEBES_CALL thebes_shape_r(const thebes_shape* shape, int32_t n, const double* theta, double* r, double* drdt) {
  return guarded([&] {
    need(shape && n >= 0 && (n == 0 || (theta && r)), "invalid shape_r arguments");
    for (int i = 0; i < n; ++i) {
      r[i] = shape->shape->r(theta[i]);
      if (drdt) drdt[i] = shape->shape->drdt(theta[i]);
    }
  });
}

int32_t THEBES_CALL thebes_tmatrix_new(const thebes_shape* shape, double k, double m_re, double m_im, int32_t nmax, int32_t nquad,
                                       const thebes_options* opts, thebes_tmatrix** out) {
  return guarded([&] {
    need(shape && out && nquad >= 1, "tmatrix_new needs a shape, an output pointer and nquad >= 1");
    auto t = std::make_unique<thebes_tmatrix>();
    t->shape = shape->shape;
    t->k = k;
    t->m = cdouble(m_re, m_im);
    t->nmax = nmax;
    t->nquad = nquad;
    Params p{t->shape, k, t->m, nmax, nquad};
    t->r = solve_t(p, to_options(opts));
    *out = t.release();
  });
}

int32_t THEBES_CALL thebes_estimate_nmax_nquad(const thebes_shape* shape, double k, double m_re, double m_im,
                                               const thebes_options* opts, double accuracy, int32_t* nmax, int32_t* nquad) {
  return guarded([&] {
    need(shape && nmax && nquad && k > 0 && accuracy > 0, "estimate_nmax_nquad needs a shape, k > 0, accuracy > 0 and outputs");
    Params p{shape->shape, k, cdouble(m_re, m_im), 0, 0};
    int n = 0, nq = 0;
    double e = 0;
    const Options o = to_options(opts);
    if (!estimate_nmax_nquad(p, o, accuracy, n, nq, &e))
      throw std::runtime_error("no nmax converges Cext for this particle at this wavelength (beyond double precision); set nmax manually");
    o.log("nmax = " + std::to_string(n) + ", nquad = " + std::to_string(nq) + ", estimated relative error of Cext " + std::to_string(e));
    *nmax = n;
    *nquad = nq;
  });
}

int32_t THEBES_CALL thebes_estimate_nmax_nquad_err(const thebes_shape* shape, double k, double m_re, double m_im,
                                                   const thebes_options* opts, double accuracy, int32_t* nmax, int32_t* nquad,
                                                   double* err) {
  return guarded([&] {
    need(shape && nmax && nquad && k > 0 && accuracy > 0, "estimate_nmax_nquad needs a shape, k > 0, accuracy > 0 and outputs");
    Params p{shape->shape, k, cdouble(m_re, m_im), std::max(0, *nmax), std::max(0, *nquad)};
    int n = 0, nq = 0;
    double e = 0;
    const bool ok = estimate_nmax_nquad(p, to_options(opts), accuracy, n, nq, &e);
    if (err) *err = e;
    if (!ok) throw std::runtime_error("no nmax converges Cext for this particle at this wavelength (beyond double precision); set nmax manually");
    *nmax = n;
    *nquad = nq;
  });
}

int32_t THEBES_CALL thebes_estimate_nmax_nquad_range(const thebes_shape* shape, int32_t n_lambda, const double* lambda,
                                                     const double* n, double n_host, const thebes_options* opts, double accuracy,
                                                     int32_t* nmax, int32_t* nquad, double* err) {
  return guarded([&] {
    need(shape && n_lambda >= 1 && lambda && n && nmax && nquad && n_host > 0 && accuracy > 0, "invalid estimate_nmax_nquad_range arguments");
    std::vector<double> l(lambda, lambda + n_lambda);
    std::vector<cdouble> idx(n_lambda);
    for (int i = 0; i < n_lambda; ++i) idx[i] = cdouble(n[2*i], n[2*i + 1]);
    const auto sp = SpectrumParams::from_index(shape->shape, l, idx, n_host, std::max(0, *nmax), std::max(0, *nquad));
    const Options o = to_options(opts);
    int N = 0, nq = 0;
    double e = 0;
    std::string note;
    const bool ok = estimate_nmax_nquad_spectrum(sp, o, accuracy, N, nq, &e, &note);
    if (err) *err = e;
    if (!ok) throw std::runtime_error("no nmax converges Cext for this particle: " + note + "set nmax manually");
    if (!note.empty()) o.log(note);
    *nmax = N;
    *nquad = nq;
  });
}

int32_t THEBES_CALL thebes_estimate_error(const thebes_shape* shape, int32_t n_lambda, const double* lambda, const double* n,
                                          double n_host, const thebes_options* opts, int32_t nmax, int32_t nquad, double* err,
                                          int32_t* wiscombe) {
  return guarded([&] {
    need(shape && n_lambda >= 1 && lambda && n && err && n_host > 0 && nmax >= 1 && nquad >= 1, "invalid estimate_error arguments");
    std::vector<double> l(lambda, lambda + n_lambda);
    std::vector<cdouble> idx(n_lambda);
    for (int i = 0; i < n_lambda; ++i) idx[i] = cdouble(n[2*i], n[2*i + 1]);
    const auto sp = SpectrumParams::from_index(shape->shape, l, idx, n_host, nmax, nquad);
    int w = 0;
    *err = estimate_error_spectrum(sp, to_options(opts), &w);
    if (wiscombe) *wiscombe = w;
  });
}

void THEBES_CALL thebes_tmatrix_free(thebes_tmatrix* t) { delete t; }

int32_t THEBES_CALL thebes_tmatrix_info(const thebes_tmatrix* t, int32_t* nmax, int32_t* delta, int32_t* nq, int32_t* nb,
                                        int32_t* hr) {
  return guarded([&] {
    need(t, "NULL T-matrix");
    if (nmax) *nmax = t->nmax;
    if (delta) *delta = t->r.delta;
    if (nq) *nq = t->r.nq;
    if (nb) *nb = t->r.nb;
    if (hr) *hr = has_r(t) ? 1 : 0;
  });
}

int32_t THEBES_CALL thebes_tmatrix_oa(const thebes_tmatrix* t, double* q) {
  return guarded([&] {
    need(t && q, "NULL T-matrix or output");
    put_q(q, t->r.oa);
  });
}

int32_t THEBES_CALL thebes_tmatrix_block(const thebes_tmatrix* t, int32_t m, int32_t which, double* buf, int32_t capacity,
                                         int32_t* dim) {
  g_error.clear();
  int rc = THEBES_OK;
  const int g = guarded([&] {
    need(t && dim && (which == 0 || which == 1), "invalid tmatrix_block arguments");
    const TRm* blk = nullptr;
    for (const auto& b : t->r.tr)
      if (b.m == m) blk = &b;
    need(blk != nullptr, "azimuthal order m not available in this T-matrix");
    if (which == 1 && !blk->has_r) throw StateError("R was not computed (set get_r)");
    const MatrixXcd M = full_matrix(which == 0 ? blk->T : blk->R);
    *dim = static_cast<int>(M.rows());
    const long long needd = 2LL*M.rows()*M.cols();
    if (!buf || capacity < needd) {
      rc = THEBES_E_BUFFER;
      throw std::length_error("buffer too small: need " + std::to_string(needd) + " doubles");
    }
    for (Eigen::Index j = 0; j < M.cols(); ++j)
      for (Eigen::Index i = 0; i < M.rows(); ++i) {
        buf[2*(i + j*M.rows())] = M(i, j).real();
        buf[2*(i + j*M.rows()) + 1] = M(i, j).imag();
      }
  });
  return rc != THEBES_OK ? rc : g;
}

int32_t THEBES_CALL thebes_fixed(const thebes_tmatrix* t, const thebes_incidence* inc, double* q) {
  return guarded([&] {
    need(t && q, "NULL T-matrix or output");
    put_q(q, fixed_cross_sections(t->k, coeffs_for(t, make_incident(to_incidence(inc), t->nmax)), t->shape->r_volume_equivalent()));
  });
}

int32_t THEBES_CALL thebes_coefficients(const thebes_tmatrix* t, const thebes_incidence* inc, int32_t capacity, double* anm,
                                        double* bnm, double* cnm, double* dnm, int32_t* count) {
  g_error.clear();
  int rc = THEBES_OK;
  const int g = guarded([&] {
    need(t, "NULL T-matrix");
    const int P = p_count(t->nmax);
    if (count) *count = P;
    if ((cnm || dnm) && !has_r(t)) throw StateError("R was not computed (set get_r)");
    if ((anm || bnm || cnm || dnm) && capacity < 2*P) {
      rc = THEBES_E_BUFFER;
      throw std::length_error("buffer too small: need " + std::to_string(2*P) + " doubles per array");
    }
    const auto f = coeffs_for(t, make_incident(to_incidence(inc), t->nmax));
    if (anm) put_complex(anm, f.anm);
    if (bnm) put_complex(bnm, f.bnm);
    if (cnm) put_complex(cnm, f.cnm);
    if (dnm) put_complex(dnm, f.dnm);
  });
  return rc != THEBES_OK ? rc : g;
}

int32_t THEBES_CALL thebes_surface_field(const thebes_tmatrix* t, const thebes_incidence* inc, int32_t nquad_field, double* out) {
  return guarded([&] {
    need(t && out && nquad_field >= 1, "invalid surface_field arguments");
    if (!has_r(t)) throw StateError("R was not computed (set get_r)");
    const auto f = coeffs_for(t, make_incident(to_incidence(inc), t->nmax));
    put_field(out, surface_field(f, t->k, t->m, t->shape, nquad_field));
  });
}

int32_t THEBES_CALL thebes_field(const thebes_tmatrix* t, const thebes_incidence* inc_lab, int32_t n, const double* x,
                                 const double* y, const double* z, double* E, double* H) {
  return guarded([&] {
    need(t && x && y && z && (E || H) && n >= 0, "invalid field arguments");
    if (!has_r(t)) throw StateError("R was not computed (set get_r)");
    const Incidence inc = to_incidence(inc_lab);
    const auto f = coeffs_for(t, make_incident(inc, t->nmax));
    const auto nf = near_field(f, inc, t->k, t->m, t->shape, Eigen::Map<const VectorXd>(x, n), Eigen::Map<const VectorXd>(y, n),
                               Eigen::Map<const VectorXd>(z, n));
    for (int i = 0; i < n; ++i)
      for (int c = 0; c < 3; ++c) {
        if (E) {
          E[6*i + 2*c] = nf.E(c, i).real();
          E[6*i + 2*c + 1] = nf.E(c, i).imag();
        }
        if (H) {
          H[6*i + 2*c] = nf.H(c, i).real();
          H[6*i + 2*c + 1] = nf.H(c, i).imag();
        }
      }
  });
}

int32_t THEBES_CALL thebes_scattering_matrix(const thebes_tmatrix* t, int32_t n_theta, double* out, double* g) {
  return guarded([&] {
    need(t && out && n_theta >= 2, "scattering_matrix needs a T-matrix, out and n_theta >= 2");
    need(static_cast<int>(t->r.tr.size()) == t->nmax + 1, "scattering matrix needs all azimuthal orders m = 0..nmax");
    const auto sm = scattering_matrix_oa(t->r.tr, t->k, t->r.oa.Csca, n_theta);
    for (int i = 0; i < n_theta; ++i) {
      double* row = out + 7*i;
      row[0] = sm.theta_deg(i);
      row[1] = sm.F11(i);
      row[2] = sm.F22(i);
      row[3] = sm.F33(i);
      row[4] = sm.F44(i);
      row[5] = sm.F12(i);
      row[6] = sm.F34(i);
    }
    put(g, sm.g);
  });
}

int32_t THEBES_CALL thebes_spectrum(const thebes_shape* shape, int32_t n_lambda, const double* lambda, const double* n,
                                    double n_host, int32_t nmax, int32_t nquad, const thebes_options* opts,
                                    const thebes_incidence* inc, int32_t nquad_field, double* out) {
  return guarded([&] {
    need(shape && n_lambda >= 1 && lambda && n && out && n_host > 0, "invalid spectrum arguments");
    need(nquad_field <= 0 || inc, "surface fields need an incidence");
    std::vector<double> l(lambda, lambda + n_lambda);
    std::vector<cdouble> idx(n_lambda);
    for (int i = 0; i < n_lambda; ++i) idx[i] = cdouble(n[2*i], n[2*i + 1]);
    const auto sp = SpectrumParams::from_index(shape->shape, l, idx, n_host, nmax, nquad);
    Options o = to_options(opts);
    SpectrumResult r;
    if (!inc)
      r = solve_t_spectrum(sp, o);
    else if (nquad_field > 0)
      r = solve_surface_field_spectrum(sp, to_incidence(inc), nquad_field, o);
    else
      r = solve_fixed_spectrum(sp, to_incidence(inc), o);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    for (int i = 0; i < n_lambda; ++i) {
      double* row = out + THEBES_SPEC_NCOLS*i;
      for (int c = 0; c < THEBES_SPEC_NCOLS; ++c) row[c] = nan;
      put_q(row + THEBES_SPEC_OA, r.oa[i]);
      if (!r.fixed.empty()) put_q(row + THEBES_SPEC_FIXED, r.fixed[i]);
      if (!r.fields.empty()) put_field(row + THEBES_SPEC_FIELD, r.fields[i]);
    }
  });
}

int32_t THEBES_CALL thebes_spectrum_oriented(const thebes_shape* shape, int32_t n_lambda, const double* lambda, const double* n,
                                             double n_host, int32_t nmax, int32_t nquad, const thebes_options* opts,
                                             const thebes_orientation* orient, const double* stokes, double* out) {
  return guarded([&] {
    need(shape && n_lambda >= 1 && lambda && n && out && n_host > 0, "invalid spectrum arguments");
    const Orientation o = to_orientation(orient);
    const Stokes st = to_stokes(stokes);
    std::vector<double> l(lambda, lambda + n_lambda);
    std::vector<cdouble> idx(n_lambda);
    for (int i = 0; i < n_lambda; ++i) idx[i] = cdouble(n[2*i], n[2*i + 1]);
    const auto sp = SpectrumParams::from_index(shape->shape, l, idx, n_host, nmax, nquad);
    const SpectrumResult r = solve_oriented_spectrum(sp, o, st, to_options(opts));
    for (int i = 0; i < n_lambda; ++i) {
      double* row = out + THEBES_ORIENT_NCOLS*i;
      row[THEBES_ORIENT_CEXT] = r.oriented[i].c.Cext;
      row[THEBES_ORIENT_CSCA] = r.oriented[i].c.Csca;
      row[THEBES_ORIENT_CABS] = r.oriented[i].c.Cabs;
      row[THEBES_ORIENT_CEXT_OA] = r.oa[i].Cext;
      row[THEBES_ORIENT_CSCA_OA] = r.oa[i].Csca;
      row[THEBES_ORIENT_CABS_OA] = r.oa[i].Cabs;
    }
  });
}

int32_t THEBES_CALL thebes_tmatrix_oriented(const thebes_tmatrix* t, const thebes_orientation* orient, const double* stokes,
                                            double* out) {
  return guarded([&] {
    need(t && out, "invalid tmatrix_oriented arguments");
    const OrientedCrossSections r =
        oriented_cross_sections(t->k, t->nmax, t->r.tr, to_orientation(orient), to_stokes(stokes), t->shape->r_volume_equivalent());
    out[THEBES_OR_CEXT] = r.c.Cext;
    out[THEBES_OR_CSCA] = r.c.Csca;
    out[THEBES_OR_CABS] = r.c.Cabs;
    for (int k = 0; k < 4; ++k) {
      out[THEBES_OR_KEXT + k] = r.Kext[k];
      out[THEBES_OR_KSCA + k] = r.Ksca[k];
      out[THEBES_OR_KABS + k] = r.Kabs[k];
    }
  });
}

int32_t THEBES_CALL thebes_eps(int32_t material, int32_t n, const double* lambda, double* eps) {
  return guarded([&] {
    need(material >= 0 && material <= 2 && n >= 0 && (n == 0 || (lambda && eps)), "invalid eps arguments");
    for (int i = 0; i < n; ++i) {
      const cdouble e = material == THEBES_MAT_AU ? eps_au(lambda[i]) : material == THEBES_MAT_AG ? eps_ag(lambda[i]) : eps_si(lambda[i]);
      eps[2*i] = e.real();
      eps[2*i + 1] = e.imag();
    }
  });
}

int32_t THEBES_CALL thebes_index(int32_t material, int32_t n, const double* lambda, double* index) {
  return guarded([&] {
    need(material >= 0 && material <= 2 && n >= 0 && (n == 0 || (lambda && index)), "invalid index arguments");
    for (int i = 0; i < n; ++i) {
      const cdouble v = material == THEBES_MAT_AU ? n_au(lambda[i]) : material == THEBES_MAT_AG ? n_ag(lambda[i]) : n_si(lambda[i]);
      index[2*i] = v.real();
      index[2*i + 1] = v.imag();
    }
  });
}

}  // extern "C"
