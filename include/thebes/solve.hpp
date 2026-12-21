#pragma once

#include <functional>
#include <string>
#include <vector>

#include "thebes/bessel_products.hpp"
#include "thebes/cross_sections.hpp"
#include "thebes/field_coeffs.hpp"
#include "thebes/fields.hpp"
#include "thebes/incident.hpp"
#include "thebes/geometry.hpp"
#include "thebes/mode_matrix.hpp"
#include "thebes/orientation.hpp"

namespace thebes {

// Simulation parameters for one wavelength
struct Params {
  ShapePtr shape;    // particle shape
  double k = 1.0;    // wavenumber in the host medium, 2 pi n_host/lambda
  cdouble m = 1.0;   // relative refractive index n/n_host
  int nmax = 0;      // number of multipoles of the T-matrix
  int nquad = 0;     // number of quadrature angles on (0, pi/2)
};

// Largest nmax and nquad accepted, far beyond what double precision can use: they guard against exhausting the memory
constexpr int kMaxNmax = 400;
constexpr int kMaxNquad = 20000;

// Checks a shape, a finite k > 0, a finite m and nmax, nquad <= the limits; nmax and nquad <= 0 are accepted (automatic) unless
// fixed is true; throws std::invalid_argument naming the caller
void check_params(const Params& p, const char* caller, bool fixed);

// Bessel-product algorithm selection
enum class Algorithm { Auto, Spheroid, Generic };

// Optional settings
struct Options {
  bool get_r = false;                            // also compute R (needed for internal and surface fields)
  int delta = 0;                                 // extra multipoles nq = nmax + delta; negative means estimate
  int nb = 0;                                    // orders for Bessel products; <= 0 means estimate
  std::vector<int> mvalues;                      // azimuthal orders m; empty means 0..nmax
  bool symmetric_t = false;                       // symmetrize T using its upper triangle
  Algorithm algorithm = Algorithm::Auto;         // spheroid algorithm for spheroids, generic otherwise
  std::function<void(const std::string&)> log;   // progress messages (none by default)
};

// Results of solve_t
struct SolveTResult {
  CrossSections oa;  // orientation-averaged cross-sections and efficiencies
  TRList tr;         // T (and R) matrices for each m, up to nmax
  int delta = 0;     // delta used
  int nq = 0;        // multipoles used for P and Q
  int nb = 0;        // orders used for the Bessel products
};

// Resolves Algorithm::Auto for a shape
BesselProductMode product_mode(const Options& opts, const Shape& shape);

// T-matrix and orientation-averaged cross-sections; geometry is built if not given
SolveTResult solve_t(const Params& p, const Options& opts = {}, const Geometry* geom = nullptr);

// nb for accurate Bessel products at accuracy acc; k and m may hold several wavelengths
int estimate_nb(int nq, const Geometry& geom, const std::vector<double>& k, const std::vector<cdouble>& m, double acc = 1e-13);

// delta from the convergence of the n, n' <= 2 block of T for azimuthal order 1; returns -1 if not found
int estimate_delta(const Geometry& geom, double k, cdouble m, int nqmax = 80, double* err = nullptr,
                   BesselProductMode mode = BesselProductMode::Spheroid);

// Number of terms of the Mie series for size parameter x (Wiscombe 1980); the smallest nmax that automatic estimates accept,
// with x = k r_max
int wiscombe_nmax(double x);

// Empirical nmax for spheroids and nanorods (length/diameter >= 1), fitted to scans of <Cext> for aspect ratios 0.1-20 (rods 1-20,
// caps 0-1) and x = k r_max up to about 30: never below the Wiscombe value; -1 for other shapes. Spheroids: the nmax that gives a
// relative error of 1e-8 (upper 90% quantile); nanorods: the order where double precision stops the convergence (median)
int empirical_nmax(const Shape& s, double k, cdouble m);

// Empirical nquad for nmax (spheroids and nanorods, as above), never below the smallest nquad that the scans try; -1 for other shapes
int empirical_nquad(const Shape& s, int nmax);

// Convergence of <Cext> (azimuthal orders 0 and 1) with nmax. For each nmax >= the Wiscombe value: the nquad that converges <Cext>
// (never decreasing with nmax), <Cext> and its estimated relative error, the largest change over the next four orders and the
// remaining change with nquad. The scan stops when the precision is lost (nquad no longer converges, or negative absorption),
// after twelve orders without improvement, or extra orders after reaching maxAcc. p.nmax > 0 gives one entry, with nquad converged
// at that nmax; p.nquad > 0 keeps nquad fixed.
struct NmaxScan {
  std::vector<int> nmax, nquad;
  std::vector<double> cext, err;
  int best = -1;                     // index of the first entry with err <= maxAcc, else of the smallest err; -1 if none
  int wiscombe = 0;                  // Wiscombe value for x = k r_max
  bool stopped_by_precision = false;
};
NmaxScan scan_nmax(const Params& p, const Options& opts = {}, double maxAcc = 1e-8, int extra = 0);

// Best nmax at the given nquad (or with nquad converged when p.nquad <= 0); -1 if none
int estimate_nmax(const Params& p, const Options& opts = {}, double maxAcc = 1e-8, double* err = nullptr);

// nquad that converges <Cext> at p.nmax, or the best at the precision limit
int estimate_nquad(const Params& p, const Options& opts = {}, double maxAcc = 1e-8, double* err = nullptr);

// nmax and nquad (a value > 0 in p is kept). With both automatic, spheroids and nanorods first try the empirical formulas, accepted
// when <Cext> changes by no more than maxAcc (nanorods: the larger of maxAcc and their reachable error) to nmax + 4 and 1.5 nquad;
// otherwise, and for other shapes, nmax is scanned. err receives the estimated relative error of <Cext>, which is larger than maxAcc
// when double precision does not allow it; returns false if no nmax at or above the Wiscombe value gives an error below 0.5
bool estimate_nmax_nquad(const Params& p, const Options& opts, double maxAcc, int& nmax, int& nquad, double* err = nullptr);

// Quick estimate of the relative error of <Cext> for the given p.nmax and p.nquad (both >= 1): the larger relative change of <Cext>
// (azimuthal orders 0 and 1) to nmax + 4 and to 1.5 nquad, two more T-matrices for these orders. It sees truncation and lost
// precision, but not the stable wrong values below the Wiscombe value, which wiscombe receives (for k r_max) so that the caller can
// warn when nmax is below it; infinity if a value is not finite
double estimate_error(const Params& p, const Options& opts = {}, int* wiscombe = nullptr);

// Results of solve_fixed
struct FixedResult {
  CrossSections fixed;       // cross-sections and efficiencies for the given incidence
  CrossSections oa;          // orientation-averaged cross-sections and efficiencies
  FieldCoefficients coeffs;  // incident, scattered (and internal if R was computed) coefficients
  TRList tr;
  int delta = 0, nq = 0, nb = 0;
};

// Cross-sections and field coefficients for a fixed orientation and the lab-frame wave inc (coefficients in the particle frame)
FixedResult solve_fixed(const Params& p, const Incidence& inc, const Options& opts = {}, const Geometry* geom = nullptr);

// As above for an incidence given in the particle frame (low level)
FixedResult solve_fixed(const Params& p, const IncidentParams& inc, const Options& opts = {}, const Geometry* geom = nullptr);

// Results of solve_surface_field
struct SurfaceFieldResult {
  FixedResult fixed;
  SurfaceField field;
};

// Fixed orientation plus the surface field and its averages on nquad_field points per half range
SurfaceFieldResult solve_surface_field(const Params& p, const Incidence& inc, int nquad_field, Options opts = {});

// As above for an incidence given in the particle frame (low level)
SurfaceFieldResult solve_surface_field(const Params& p, const IncidentParams& inc, int nquad_field, Options opts = {});

// Several wavelengths: lambda, k and m of equal length
struct SpectrumParams {
  ShapePtr shape;
  std::vector<double> lambda;  // vacuum wavelengths, in the units of the shape
  std::vector<double> k;       // wavenumbers in the host, 2 pi n_host/lambda
  std::vector<cdouble> m;      // relative refractive indices n/n_host
  // nmax and nquad <= 0 are chosen automatically for a relative accuracy of 1e-8 in Cext
  int nmax = 0;
  int nquad = 0;
  // Builds k and m from the particle refractive index n and the (real) host index n_host
  static SpectrumParams from_index(ShapePtr shape, const std::vector<double>& lambda, const std::vector<cdouble>& n, double n_host,
                                   int nmax, int nquad);
};

// Results of the spectrum solvers, one entry per wavelength
struct SpectrumResult {
  std::vector<double> lambda;
  std::vector<CrossSections> oa;
  std::vector<CrossSections> fixed;          // empty for solve_t_spectrum
  std::vector<FieldCoefficients> coeffs;     // empty for solve_t_spectrum
  std::vector<SurfaceField> fields;          // only for solve_surface_field_spectrum
  std::vector<OrientedCrossSections> oriented;  // only for solve_oriented_spectrum
  int delta = 0, nq = 0, nb = 0;
  int nmax = 0, nquad = 0;  // values used (chosen automatically when SpectrumParams had them <= 0)
  double auto_error = 0.0;  // estimated relative error of <Cext> when they were chosen automatically
};

// estimate_error for sp.nmax and sp.nquad (both >= 1) at estimation_wavelengths, in parallel: the largest; wiscombe receives the
// largest Wiscombe value there
double estimate_error_spectrum(const SpectrumParams& sp, const Options& opts = {}, int* wiscombe = nullptr);

// Wavelengths at which a spectrum's nmax is estimated: shortest, longest, middle and largest k |m|
std::vector<std::size_t> estimation_wavelengths(const SpectrumParams& sp);

// One nmax and nquad for all wavelengths (sp.nmax or sp.nquad > 0 are kept): the largest empirical values at estimation_wavelengths
// when every check passes (see estimate_nmax_nquad), otherwise from scans at those wavelengths; err receives
// the largest estimated relative error of <Cext>, note any warning; returns false if no wavelength converges
bool estimate_nmax_nquad_spectrum(const SpectrumParams& sp, const Options& opts, double maxAcc, int& nmax, int& nquad,
                                  double* err = nullptr, std::string* note = nullptr);

// Orientation-averaged cross-sections for all wavelengths; OpenMP over wavelengths
SpectrumResult solve_t_spectrum(const SpectrumParams& sp, const Options& opts = {});

// Fixed-orientation results for all wavelengths and the lab-frame wave inc
SpectrumResult solve_fixed_spectrum(const SpectrumParams& sp, const Incidence& inc, const Options& opts = {});

// Fixed orientation and surface fields for all wavelengths
SpectrumResult solve_surface_field_spectrum(const SpectrumParams& sp, const Incidence& inc, int nquad_field, const Options& opts = {});

// Aligned or partially aligned particles and a beam of any polarization, plus the orientation averages, for all wavelengths
SpectrumResult solve_oriented_spectrum(const SpectrumParams& sp, const Orientation& orient, const Stokes& stokes, const Options& opts = {});

}  // namespace thebes
