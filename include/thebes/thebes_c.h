/* C interface to the thebes library (opaque handles, int32_t error codes, caller-allocated arrays, complex as interleaved re/im) */
#ifndef THEBES_C_H
#define THEBES_C_H

#include <stdint.h>

/* Version of this header (semantic versioning); the build reads it from here, so it is the only place to change it */
#define THEBES_VERSION_MAJOR 1
#define THEBES_VERSION_MINOR 0
#define THEBES_VERSION_PATCH 0
/* Binary interface: incremented only when a release breaks programs built against an earlier one (it is the soname) */
#define THEBES_ABI_VERSION 1

#define THEBES_STRINGIFY_(x) #x
#define THEBES_STRINGIFY(x) THEBES_STRINGIFY_(x)
#define THEBES_VERSION_STRING \
  THEBES_STRINGIFY(THEBES_VERSION_MAJOR) "." THEBES_STRINGIFY(THEBES_VERSION_MINOR) "." THEBES_STRINGIFY(THEBES_VERSION_PATCH)

#if defined(_WIN32)
#define THEBES_CALL __cdecl
#if defined(THEBES_CAPI_EXPORTS)
#define THEBES_API __declspec(dllexport)
#else
#define THEBES_API __declspec(dllimport)
#endif
#else
#define THEBES_CALL
#define THEBES_API __attribute__((visibility("default")))
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* Error codes returned by all int32_t functions */
enum {
  THEBES_OK = 0,
  THEBES_E_ARGUMENT = -1, /* invalid argument or NULL pointer */
  THEBES_E_BUFFER = -2,   /* output buffer too small (thebes_tmatrix_block, thebes_coefficients); the size needed is returned */
  THEBES_E_STATE = -3,    /* handle lacks what the call needs (e.g. R not computed) */
  THEBES_E_COMPUTE = -4,  /* numerical failure or loss of precision inside the solver */
  THEBES_E_INTERNAL = -5  /* unexpected exception */
};

/* Algorithm selection for thebes_options.algorithm */
enum { THEBES_ALGO_AUTO = 0, THEBES_ALGO_SPHEROID = 1, THEBES_ALGO_GENERIC = 2 };

/* Largest nmax and nquad accepted (far beyond what double precision can use; they guard against exhausting the memory) */
enum { THEBES_MAX_NMAX = 400, THEBES_MAX_NQUAD = 20000 };

/* Materials for thebes_eps and thebes_index */
enum { THEBES_MAT_AU = 0, THEBES_MAT_AG = 1, THEBES_MAT_SI = 2 };

/* Efficiencies (Q = C/(pi r_v^2), r_v the volume-equivalent radius), albedo and cross-sections, in arrays q[THEBES_NQ] */
enum { THEBES_QEXT = 0, THEBES_QSCA, THEBES_QABS, THEBES_ALBEDO, THEBES_CEXT, THEBES_CSCA, THEBES_CABS, THEBES_NQ };

/* Surface averages of the near field just outside the particle, in arrays out[THEBES_NFIELD] */
enum { THEBES_E2 = 0, THEBES_E2PERP, THEBES_E2PAR, THEBES_EABS, THEBES_E4, THEBES_NFIELD };

/* Columns of each row written by thebes_spectrum: orientation average, fixed orientation, surface averages */
enum {
  THEBES_SPEC_OA = 0,                                /* q layout, orientation-averaged */
  THEBES_SPEC_FIXED = THEBES_NQ,                     /* q layout, fixed orientation */
  THEBES_SPEC_FIELD = 2*THEBES_NQ,                 /* field layout */
  THEBES_SPEC_NCOLS = 2*THEBES_NQ + THEBES_NFIELD
};

/* Columns of each row written by thebes_spectrum_oriented: cross sections for the beam, then the orientation averages */
enum {
  THEBES_ORIENT_CEXT = 0, THEBES_ORIENT_CSCA, THEBES_ORIENT_CABS,
  THEBES_ORIENT_CEXT_OA, THEBES_ORIENT_CSCA_OA, THEBES_ORIENT_CABS_OA,
  THEBES_ORIENT_NCOLS
};

/* Values written by thebes_tmatrix_oriented: the cross sections, then C = K0 + K1 Q/I + K2 U/I + K3 V/I for each */
enum {
  THEBES_OR_CEXT = 0, THEBES_OR_CSCA, THEBES_OR_CABS,
  THEBES_OR_KEXT = 3, THEBES_OR_KSCA = 7, THEBES_OR_KABS = 11,
  THEBES_OR_NVALUES = 15
};

typedef struct thebes_shape thebes_shape;
typedef struct thebes_tmatrix thebes_tmatrix;

/* Particle axis relative to the beam, which travels along the lab z axis; the polarization reference is the lab x axis.
   beta: angle between axis and beam; alpha: azimuth of the axis from x; spread: angular spread of the axis
   (von Mises-Fisher, kappa = 1/spread^2; 0 = aligned); angles in radians; n_gamma, n_psi: quadrature points (<= 0: 16, 24).
   Fill with thebes_orientation_default first: it sets size, which lets later versions add fields */
typedef struct thebes_orientation {
  int32_t size; /* sizeof(thebes_orientation), set by thebes_orientation_default */
  double beta;
  double alpha;
  double spread;
  int32_t n_gamma;
  int32_t n_psi;
} thebes_orientation;

/* Linearly polarized plane wave in the lab frame, as in scattnlay: the wave travels along +z with E = cos(psi) x + sin(psi) y
   (psi = 0: E along x), and the particle axis is at angle beta from the beam and azimuth alpha from x, as in thebes_orientation;
   angles in radians. Wherever a thebes_incidence pointer may be NULL it means beta = alpha = psi = 0: wave along the axis, E along x.
   Fill with thebes_incidence_default first: it sets size, which lets later versions add fields */
typedef struct thebes_incidence {
  int32_t size; /* sizeof(thebes_incidence), set by thebes_incidence_default */
  double beta;
  double alpha;
  double psi;
} thebes_incidence;

/* Solver options; fill with thebes_options_default first: it sets size, which lets later versions add fields */
typedef struct thebes_options {
  int32_t size;        /* sizeof(thebes_options), set by thebes_options_default */
  int32_t get_r;       /* nonzero: also compute R (required for internal coefficients and surface fields) */
  int32_t delta;       /* extra multipoles nq = nmax + delta; negative: estimate */
  int32_t nb;          /* orders for Bessel products; <= 0: estimate */
  int32_t symmetric_t; /* nonzero: symmetrize T */
  int32_t algorithm;   /* THEBES_ALGO_* */
} thebes_options;

/* Receives progress and warning messages; user is the pointer given to thebes_set_log */
typedef void(THEBES_CALL* thebes_log_fn)(const char* message, void* user);

/* Library version string, e.g. "1.0.0"; equal to THEBES_VERSION_STRING when header and library match */
THEBES_API const char* THEBES_CALL thebes_version(void);
/* THEBES_ABI_VERSION of the library: a program should refuse a library whose value differs from that of its header */
THEBES_API int32_t THEBES_CALL thebes_abi_version(void);
/* Message of the last error in the calling thread (empty if none); valid until the next call in that thread */
THEBES_API const char* THEBES_CALL thebes_last_error(void);
/* Installs a global message callback (NULL to disable). Calls are serialized, but may come from any thread that runs a
   calculation; the callback may call thebes_set_log */
THEBES_API void THEBES_CALL thebes_set_log(thebes_log_fn fn, void* user);
/* Number of threads for spectra, scattering matrices and near fields in every later call from any thread (<= 0: all processors);
   no effect without OpenMP */
THEBES_API void THEBES_CALL thebes_set_num_threads(int32_t n);
/* Default options: no R, delta = 0, nb estimated, no symmetrization, automatic algorithm. Every function that takes options
   (NULL means these defaults) returns THEBES_E_ARGUMENT if size was not set by this function, or if the structure is larger than
   the library knows and the unknown fields are not zero (a program built for a newer version); the same holds for
   thebes_incidence and thebes_orientation */
THEBES_API void THEBES_CALL thebes_options_default(thebes_options* opts);
/* Default incidence: wave along the particle axis (beta = alpha = 0), E along x (psi = 0); size as for options */
THEBES_API void THEBES_CALL thebes_incidence_default(thebes_incidence* inc);
/* Default orientation: axis along the beam (beta = alpha = 0), aligned (spread = 0), default quadrature; size as for options */
THEBES_API void THEBES_CALL thebes_orientation_default(thebes_orientation* orient);

/* Spheroid of transverse diameter (along x and y) and length along the symmetry axis z; length > diameter is prolate */
THEBES_API int32_t THEBES_CALL thebes_spheroid_new(double diameter, double length, thebes_shape** out);
/* Spheroid from the volume-equivalent radius r_v and the aspect ratio length/diameter (> 1 prolate, < 1 oblate) */
THEBES_API int32_t THEBES_CALL thebes_spheroid_new_rev(double r_v, double aspect, thebes_shape** out);
/* Nanorod: cylinder of the given diameter, closed by half-spheroid caps of height cap_height along the axis (0: flat ends,
   diameter/2: hemispheres), of total length length (caps included); 0 <= cap_height <= length/2 */
THEBES_API int32_t THEBES_CALL thebes_nanorod_new(double diameter, double length, double cap_height, thebes_shape** out);
/* Nanorod from the volume-equivalent radius r_v, the aspect ratio length/diameter and the cap aspect ratio cap_height/radius
   (0 <= cap_aspect <= aspect) */
THEBES_API int32_t THEBES_CALL thebes_nanorod_new_rev(double r_v, double aspect, double cap_aspect, thebes_shape** out);
/* Chebyshev particle r = r0 (1 + eps cos(n theta)), |eps| < 1, n even >= 2 (Mishchenko NP = n) */
THEBES_API int32_t THEBES_CALL thebes_chebyshev_new(double r0, double eps, int32_t n, thebes_shape** out);
/* Chebyshev particle from the volume-equivalent radius r_v */
THEBES_API int32_t THEBES_CALL thebes_chebyshev_new_rev(double r_v, double eps, int32_t n, thebes_shape** out);
THEBES_API void THEBES_CALL thebes_shape_free(thebes_shape* shape);
/* Volume, surface area, minimum and maximum radius and volume-equivalent radius r_v; any output pointer may be NULL */
THEBES_API int32_t THEBES_CALL thebes_shape_info(const thebes_shape* shape, double* volume, double* surface, double* r_min,
                                                 double* r_max, double* r_v);
/* r(theta) and dr/dtheta at n angles (radians); drdt may be NULL */
THEBES_API int32_t THEBES_CALL thebes_shape_r(const thebes_shape* shape, int32_t n, const double* theta, double* r, double* drdt);

/* T-matrix for the wavenumber k = 2 pi n_host/lambda in the host and the relative refractive index m = n/n_host;
   nmax multipoles (1..THEBES_MAX_NMAX), nquad quadrature points per half range (1..THEBES_MAX_NQUAD); opts may be NULL */
THEBES_API int32_t THEBES_CALL thebes_tmatrix_new(const thebes_shape* shape, double k, double m_re, double m_im, int32_t nmax,
                                                  int32_t nquad, const thebes_options* opts, thebes_tmatrix** out);
/* nmax and nquad that converge the orientation-averaged Cext to the relative accuracy (e.g. 1e-8), or the best that double
   precision allows: nmax is at least the Wiscombe value for k r_max, and the estimated error is logged. Fails with
   THEBES_E_COMPUTE only if no nmax gives an estimated error below 0.5 */
THEBES_API int32_t THEBES_CALL thebes_estimate_nmax_nquad(const thebes_shape* shape, double k, double m_re, double m_im,
                                                          const thebes_options* opts, double accuracy, int32_t* nmax, int32_t* nquad);
/* The same, with the estimated relative error of Cext in err (may be NULL); *nmax or *nquad > 0 on entry are kept, and only the
   other one is estimated */
THEBES_API int32_t THEBES_CALL thebes_estimate_nmax_nquad_err(const thebes_shape* shape, double k, double m_re, double m_im,
                                                              const thebes_options* opts, double accuracy, int32_t* nmax,
                                                              int32_t* nquad, double* err);
/* One nmax and nquad for a whole spectrum (arguments as in thebes_spectrum): estimated at the shortest, middle and longest
   wavelengths and at the largest k|m|, and chosen for the smallest worst-case error; *nmax or *nquad > 0 on entry are kept */
THEBES_API int32_t THEBES_CALL thebes_estimate_nmax_nquad_range(const thebes_shape* shape, int32_t n_lambda, const double* lambda,
                                                                const double* n, double n_host, const thebes_options* opts,
                                                                double accuracy, int32_t* nmax, int32_t* nquad, double* err);
/* Quick estimate of the relative error of Cext for given nmax and nquad (both >= 1), at one wavelength (n_lambda = 1) or for a
   spectrum (arguments as in thebes_spectrum; the worst of the estimation wavelengths): the larger relative change of Cext
   (azimuthal orders 0 and 1) to nmax + 4 and to 1.5 nquad, two more T-matrices for these orders per wavelength. It sees
   truncation and lost precision, but not the stable wrong values below the Wiscombe value, which wiscombe receives (the largest
   over those wavelengths; may be NULL) so that the caller can warn when nmax is below it */
THEBES_API int32_t THEBES_CALL thebes_estimate_error(const thebes_shape* shape, int32_t n_lambda, const double* lambda, const double* n,
                                                     double n_host, const thebes_options* opts, int32_t nmax, int32_t nquad,
                                                     double* err, int32_t* wiscombe);
THEBES_API void THEBES_CALL thebes_tmatrix_free(thebes_tmatrix* t);
/* Any output pointer may be NULL */
THEBES_API int32_t THEBES_CALL thebes_tmatrix_info(const thebes_tmatrix* t, int32_t* nmax, int32_t* delta, int32_t* nq, int32_t* nb,
                                                   int32_t* has_r);
/* Orientation-averaged efficiencies, albedo and cross-sections into q[THEBES_NQ] */
THEBES_API int32_t THEBES_CALL thebes_tmatrix_oa(const thebes_tmatrix* t, double* q);
/* Full matrix for the azimuthal order m (which = 0: T, 1: R) as [T11 T12; T21 T22], n = max(m,1)..nmax in each block, magnetic
   modes first; column-major, interleaved re/im; capacity in doubles; dim receives 2*(nmax - max(m,1) + 1);
   returns THEBES_E_BUFFER, with dim set, if capacity < 2*dim*dim */
THEBES_API int32_t THEBES_CALL thebes_tmatrix_block(const thebes_tmatrix* t, int32_t m, int32_t which, double* buf,
                                                    int32_t capacity, int32_t* dim);
/* Fixed-orientation efficiencies, albedo and cross-sections into q[THEBES_NQ] for the wave inc (NULL: the default) */
THEBES_API int32_t THEBES_CALL thebes_fixed(const thebes_tmatrix* t, const thebes_incidence* inc, double* q);
/* Expansion coefficients for the wave inc (NULL: the default), in the particle frame (z along the symmetry axis, the lab frame
   turned by alpha about z and then by beta about the new y axis), nmax*(nmax+2) complex values each, interleaved re/im, ordered by
   p = n(n+1) + m - 1 for n = 1..nmax, m = -n..n: scattered anm (electric) and bnm (magnetic), internal cnm (magnetic) and
   dnm (electric); any array may be NULL, cnm and dnm need get_r; capacity in doubles per array; count receives nmax*(nmax+2);
   returns THEBES_E_BUFFER, with count set, if an array is given and capacity < 2*count */
THEBES_API int32_t THEBES_CALL thebes_coefficients(const thebes_tmatrix* t, const thebes_incidence* inc, int32_t capacity,
                                                   double* anm, double* bnm, double* cnm, double* dnm, int32_t* count);
/* Surface averages for the wave inc (NULL: the default) into out[THEBES_NFIELD] on nquad_field points per half range; needs get_r */
THEBES_API int32_t THEBES_CALL thebes_surface_field(const thebes_tmatrix* t, const thebes_incidence* inc, int32_t nquad_field,
                                                    double* out);
/* Near field at n points (x, y, z) of the lab frame (shape units, particle at the origin) for the wave inc (NULL: the default)
   with E0 = 1, as scattnlay_field: internal field inside the particle, incident plus scattered field outside; needs get_r.
   E and H receive 6 doubles per point (lab x, y, z components, interleaved re/im), H in units of E0/Z with Z the impedance of the
   host; either may be NULL */
THEBES_API int32_t THEBES_CALL thebes_field(const thebes_tmatrix* t, const thebes_incidence* inc, int32_t n, const double* x,
                                            const double* y, const double* z, double* E, double* H);
/* Orientation-averaged scattering matrix at n_theta equally spaced scattering angles 0..180 deg; out is row-major [n_theta x 7]
   with columns theta (deg), F11, F22, F33, F44, F12, F34; g (asymmetry parameter) may be NULL */
THEBES_API int32_t THEBES_CALL thebes_scattering_matrix(const thebes_tmatrix* t, int32_t n_theta, double* out, double* g);
/* Spectrum over n_lambda vacuum wavelengths (shape units) with the particle refractive index n interleaved re/im and the real host
   index n_host; nmax or nquad <= 0 are chosen automatically (logged); inc NULL gives only the orientation average (others NaN);
   nquad_field > 0 adds surface averages (forces get_r); out is row-major [n_lambda x THEBES_SPEC_NCOLS]. If a wavelength fails,
   the error message names it and out is not written */
THEBES_API int32_t THEBES_CALL thebes_spectrum(const thebes_shape* shape, int32_t n_lambda, const double* lambda, const double* n,
                                               double n_host, int32_t nmax, int32_t nquad, const thebes_options* opts,
                                               const thebes_incidence* inc, int32_t nquad_field, double* out);
/* Aligned or partially aligned particles in a beam with Stokes vector stokes[4] = (I, Q, U, V), V = -2 Im(Ex Ey*), plus the
   orientation averages; arguments as in thebes_spectrum; out is row-major [n_lambda x THEBES_ORIENT_NCOLS] */
THEBES_API int32_t THEBES_CALL thebes_spectrum_oriented(const thebes_shape* shape, int32_t n_lambda, const double* lambda,
                                                        const double* n, double n_host, int32_t nmax, int32_t nquad,
                                                        const thebes_options* opts, const thebes_orientation* orient,
                                                        const double* stokes, double* out);
/* Oriented cross sections from a T-matrix (needs every m from 0 to nmax); out holds THEBES_OR_NVALUES values */
THEBES_API int32_t THEBES_CALL thebes_tmatrix_oriented(const thebes_tmatrix* t, const thebes_orientation* orient,
                                                       const double* stokes, double* out);
/* Dielectric functions of gold, silver and silicon at n wavelengths in nm; eps interleaved re/im */
THEBES_API int32_t THEBES_CALL thebes_eps(int32_t material, int32_t n, const double* lambda, double* eps);
/* Refractive indices sqrt(eps) of the same materials; index interleaved re/im */
THEBES_API int32_t THEBES_CALL thebes_index(int32_t material, int32_t n, const double* lambda, double* index);

#ifdef __cplusplus
}
#endif

#endif /* THEBES_C_H */
