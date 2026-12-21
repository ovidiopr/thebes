/* Pure C check of thebes.dll: reproduces SMARTIES case F2 (Au spheroid 90 x 30 nm in water, KxEz: axis along the lab x axis,
   E along x) and the error paths */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "thebes/thebes_c.h"

static int failures = 0;

static void check_rel(const char* what, double got, double expected, double tol) {
  const double e = fabs(got/expected - 1.0);
  printf("%-14s %.15g  (MATLAB %.15g, rel. err. %.1e)\n", what, got, expected, e);
  if (!(e < tol)) ++failures;
}

/* Log callback that reinstalls itself, which must not deadlock */
static void THEBES_CALL relog(const char* message, void* user) {
  (void)message;
  ++*(int*)user;
  thebes_set_log(relog, user);
}

/* A lab-frame incidence filled by thebes_incidence_default */
static thebes_incidence incidence(double beta, double alpha, double psi) {
  thebes_incidence inc;
  thebes_incidence_default(&inc);
  inc.beta = beta;
  inc.alpha = alpha;
  inc.psi = psi;
  return inc;
}

static void check(const char* what, int ok) {
  printf("%-40s %s\n", what, ok ? "ok" : "FAILED");
  if (!ok) ++failures;
}

int main(void) {
  const double pi = 3.14159265358979323846, lambda = 650.0, n_host = 1.33;
  const double k = 2.0*pi*n_host/lambda;
  double n[2], q[THEBES_NQ], field[THEBES_NFIELD], spec[THEBES_SPEC_NCOLS], g, r_v;
  int32_t nmax, delta, nq, nb, has_r, dim, rc, count;
  thebes_shape* shape = NULL;
  thebes_tmatrix* t = NULL;
  thebes_options opts;
  const thebes_incidence kxez = incidence(pi/2, 0.0, 0.0), kxey = incidence(pi/2, pi/2, 0.0);

  printf("thebes %s\n", thebes_version());
  check("library version matches the header", strcmp(thebes_version(), THEBES_VERSION_STRING) == 0);
  check("library ABI matches the header", thebes_abi_version() == THEBES_ABI_VERSION);
  thebes_index(THEBES_MAT_AU, 1, &lambda, n);
  thebes_options_default(&opts);
  opts.get_r = 1;
  thebes_spheroid_new(90.0, 30.0, &shape);
  thebes_shape_info(shape, NULL, NULL, NULL, NULL, &r_v);
  rc = thebes_tmatrix_new(shape, k, n[0]/n_host, n[1]/n_host, 40, 120, &opts, &t);
  check("tmatrix_new", rc == THEBES_OK);
  thebes_tmatrix_info(t, &nmax, &delta, &nq, &nb, &has_r);
  printf("nmax = %d, delta = %d, nq = %d, nb = %d, R = %d\n", nmax, delta, nq, nb, has_r);

  thebes_fixed(t, &kxez, q);
  check_rel("Cext", q[THEBES_CEXT], 162.29599945903107, 1e-11);
  check_rel("Csca", q[THEBES_CSCA], 88.59805184634851, 1e-11);
  check_rel("Cabs", q[THEBES_CABS], 73.69794761268254, 1e-11);
  check("Qext = Cext/(pi r_v^2)", fabs(q[THEBES_QEXT]*pi*r_v*r_v/q[THEBES_CEXT] - 1.0) < 1e-14);
  check("Albedo = Csca/Cext", fabs(q[THEBES_ALBEDO] - q[THEBES_CSCA]/q[THEBES_CEXT]) < 1e-15);
  thebes_tmatrix_oa(t, q);
  check_rel("Cextoa", q[THEBES_CEXT], 23273.00756719126, 1e-11);
  rc = thebes_surface_field(t, &kxez, 360, field);
  check("surface_field", rc == THEBES_OK);
  check_rel("E2", field[THEBES_E2], 2.494080674208461, 1e-11);
  check_rel("E2perp", field[THEBES_E2PERP], 2.453789938774336, 1e-11);
  check_rel("E4", field[THEBES_E4], 7.182578890982841, 1e-11);

  rc = thebes_coefficients(t, &kxez, 0, NULL, NULL, NULL, NULL, &count);
  check("coefficients count", rc == THEBES_OK && count == 40*42);
  {
    double* a = (double*)malloc(sizeof(double)*2*count);
    double* b = (double*)malloc(sizeof(double)*2*count);
    double sca = 0.0;
    int i;
    rc = thebes_coefficients(t, &kxez, 2*count, a, b, NULL, NULL, &count);
    for (i = 0; i < 2*count; ++i) sca += a[i]*a[i] + b[i]*b[i];
    thebes_fixed(t, &kxez, q);
    check("Csca from anm, bnm", rc == THEBES_OK && fabs(sca/(k*k)/q[THEBES_CSCA] - 1.0) < 1e-12);
    free(a);
    free(b);
  }

  {
    double* sm = (double*)malloc(sizeof(double)*7*181);
    double norm = 0.0;
    int i;
    rc = thebes_scattering_matrix(t, 181, sm, &g);
    for (i = 0; i < 180; ++i) {
      const double t0 = sm[7*i]*pi/180.0, t1 = sm[7*(i + 1)]*pi/180.0;
      norm += 0.25*(t1 - t0)*(sm[7*i + 1]*sin(t0) + sm[7*(i + 1) + 1]*sin(t1));
    }
    printf("asymmetry parameter g = %.6f, 0.5*int F11 sin = %.6f\n", g, norm);
    check("scattering matrix normalization", rc == THEBES_OK && fabs(norm - 1.0) < 1e-3);
    free(sm);
  }

  rc = thebes_tmatrix_block(t, 1, 0, NULL, 0, &dim);
  check("tmatrix_block reports E_BUFFER and dim", rc == THEBES_E_BUFFER && dim == 80);
  {
    double* buf = (double*)malloc(sizeof(double)*2*dim*dim);
    rc = thebes_tmatrix_block(t, 1, 0, buf, 2*dim*dim, &dim);
    check("tmatrix_block", rc == THEBES_OK && buf[0] != 0.0);
    free(buf);
  }

  rc = thebes_spectrum(shape, 1, &lambda, n, n_host, 40, 120, NULL, &kxez, 360, spec);
  check("spectrum", rc == THEBES_OK);
  check_rel("spectrum Cext", spec[THEBES_SPEC_FIXED + THEBES_CEXT], 162.29599945903107, 1e-11);
  check_rel("spectrum Cextoa", spec[THEBES_SPEC_OA + THEBES_CEXT], 23273.00756719126, 1e-11);
  check_rel("spectrum E2", spec[THEBES_SPEC_FIELD + THEBES_E2], 2.494080674208461, 1e-11);

  {
    /* m = 1 scatters nothing: the near field is the incident plane wave inside, close to and far from the particle */
    thebes_tmatrix* t1 = NULL;
    const double x[3] = {5.0, 20.0, 60.0}, y[3] = {-3.0, 10.0, 0.0}, z[3] = {2.0, 40.0, -90.0};
    /* lab frame: the wave travels along z with E = cos(psi) x + sin(psi) y whatever the axis */
    const thebes_incidence inc = incidence(0.7, 1.1, 0.4);
    const double kx = 0.0, ky = 0.0, kz = 1.0;
    const double ex = cos(inc.psi), ey = sin(inc.psi), ez = 0.0;
    double E[18], H[18], err = 0.0;
    int i;
    rc = thebes_tmatrix_new(shape, k, 1.0, 0.0, 12, 40, &opts, &t1);
    rc = rc ? rc : thebes_field(t1, &inc, 3, x, y, z, E, H);
    for (i = 0; i < 3; ++i) {
      const double a = k*(kx*x[i] + ky*y[i] + kz*z[i]), c = cos(a), s = sin(a);
      const double hx = ky*ez - kz*ey, hy = kz*ex - kx*ez, hz = kx*ey - ky*ex;
      err = fmax(err, fabs(E[6*i] - ex*c) + fabs(E[6*i + 1] - ex*s) + fabs(E[6*i + 2] - ey*c) + fabs(E[6*i + 3] - ey*s) +
                          fabs(E[6*i + 4] - ez*c) + fabs(E[6*i + 5] - ez*s));
      err = fmax(err, fabs(H[6*i] - hx*c) + fabs(H[6*i + 1] - hx*s) + fabs(H[6*i + 2] - hy*c) + fabs(H[6*i + 3] - hy*s) +
                          fabs(H[6*i + 4] - hz*c) + fabs(H[6*i + 5] - hz*s));
    }
    printf("near field for m = 1: max error %.1e\n", err);
    check("field for m = 1 is the incident wave", rc == THEBES_OK && err < 1e-6);
    thebes_tmatrix_free(t1);
  }

  {
    /* aligned particle: axis along x, beam along z, E along x (Q = I) is the fixed incidence kxez */
    thebes_orientation side;
    const double sx[4] = {1.0, 1.0, 0.0, 0.0}, sy[4] = {1.0, -1.0, 0.0, 0.0}, su[4] = {1.0, 0.0, 0.0, 0.0}, bad[4] = {1.0, 1.0, 1.0, 0.0};
    double ox[THEBES_OR_NVALUES], oy[THEBES_OR_NVALUES], ou[THEBES_OR_NVALUES], qy[THEBES_NQ], row[THEBES_ORIENT_NCOLS];
    thebes_shape* cheb = NULL;
    thebes_orientation_default(&side);
    side.beta = pi/2;
    thebes_fixed(t, &kxez, q);
    rc = thebes_tmatrix_oriented(t, &side, sx, ox);
    check("tmatrix_oriented", rc == THEBES_OK);
    check_rel("oriented Cext = fixed kxez", ox[THEBES_OR_CEXT], q[THEBES_CEXT], 1e-12);
    check_rel("oriented Csca = fixed kxez", ox[THEBES_OR_CSCA], q[THEBES_CSCA], 1e-12);
    thebes_fixed(t, &kxey, qy);
    thebes_tmatrix_oriented(t, &side, sy, oy);
    check_rel("oriented Cext = fixed kxey", oy[THEBES_OR_CEXT], qy[THEBES_CEXT], 1e-12);
    thebes_tmatrix_oriented(t, &side, su, ou);
    check_rel("unpolarized = mean of x and y", ou[THEBES_OR_CEXT], 0.5*(ox[THEBES_OR_CEXT] + oy[THEBES_OR_CEXT]), 1e-13);
    check("no circular dichroism", fabs(ou[THEBES_OR_KEXT + 3]) < 1e-12*ou[THEBES_OR_KEXT]);
    rc = thebes_tmatrix_oriented(t, &side, bad, ox);
    check("Stokes vector with Q^2 + U^2 > I^2 gives E_ARGUMENT", rc == THEBES_E_ARGUMENT);
    rc = thebes_spectrum_oriented(shape, 1, &lambda, n, n_host, 40, 120, NULL, &side, sx, row);
    check("spectrum_oriented", rc == THEBES_OK);
    check_rel("spectrum_oriented Cext = fixed kxez", row[THEBES_ORIENT_CEXT], q[THEBES_CEXT], 1e-10);
    check_rel("spectrum_oriented average", row[THEBES_ORIENT_CEXT_OA], 23273.00756719126, 1e-10);
    rc = thebes_chebyshev_new(20.0, 0.1, 4, &cheb);
    check("chebyshev_new", rc == THEBES_OK);
    thebes_shape_free(cheb);
    rc = thebes_chebyshev_new_rev(20.0, 0.1, 3, &cheb);
    check("odd Chebyshev degree gives E_ARGUMENT", rc == THEBES_E_ARGUMENT);
  }

  {
    /* automatic nmax: single wavelength with its error, a given nmax kept, and one nmax for a range */
    int32_t en = 0, eq = 0, rn = 0, rq = 0;
    double ee = -1.0, re = -1.0;
    const double lr[3] = {500.0, 650.0, 800.0};
    double nr[6];
    thebes_index(THEBES_MAT_AU, 3, lr, nr);
    rc = thebes_estimate_nmax_nquad_err(shape, k, n[0]/n_host, n[1]/n_host, NULL, 1e-8, &en, &eq, &ee);
    check("estimate_nmax_nquad_err", rc == THEBES_OK && en > 0 && eq > 0 && ee >= 0.0 && ee <= 1e-8);
    en = 12;
    eq = 0;
    rc = thebes_estimate_nmax_nquad_err(shape, k, n[0]/n_host, n[1]/n_host, NULL, 1e-8, &en, &eq, NULL);
    check("a given nmax is kept", rc == THEBES_OK && en == 12 && eq > 0);
    rc = thebes_estimate_nmax_nquad_range(shape, 3, lr, nr, 1.33, NULL, 1e-8, &rn, &rq, &re);
    check("estimate_nmax_nquad_range", rc == THEBES_OK && rn > 0 && rq > 0 && re >= 0.0);
  }

  rc = thebes_tmatrix_new(NULL, 1.0, 1.5, 0.0, 10, 30, NULL, &t);
  check("NULL shape gives E_ARGUMENT", rc == THEBES_E_ARGUMENT && strlen(thebes_last_error()) > 0);
  {
    /* structures with a size field: unset, from a newer version with unknown fields zero (accepted) or set (refused) */
    struct {
      thebes_options o;
      int32_t future[2];
    } newer;
    thebes_options unset;
    thebes_orientation orient_unset;
    thebes_tmatrix* t3 = NULL;
    const double s1[4] = {1.0, 0.0, 0.0, 0.0};
    double o3[THEBES_OR_NVALUES];
    memset(&unset, 0, sizeof unset);
    rc = thebes_tmatrix_new(shape, 0.05, 1.5, 0.0, 4, 20, &unset, &t3);
    check("options without size give E_ARGUMENT", rc == THEBES_E_ARGUMENT && t3 == NULL);
    printf("  last error: %s\n", thebes_last_error());
    memset(&newer, 0, sizeof newer);
    thebes_options_default(&newer.o);
    newer.o.size = (int32_t)sizeof newer;
    rc = thebes_tmatrix_new(shape, 0.05, 1.5, 0.0, 4, 20, &newer.o, &t3);
    check("larger options with zero extra fields are accepted", rc == THEBES_OK);
    memset(&orient_unset, 0, sizeof orient_unset);
    rc = rc ? rc : thebes_tmatrix_oriented(t3, &orient_unset, s1, o3);
    check("orientation without size gives E_ARGUMENT", rc == THEBES_E_ARGUMENT);
    thebes_tmatrix_free(t3);
    t3 = NULL;
    newer.future[1] = 1;
    rc = thebes_tmatrix_new(shape, 0.05, 1.5, 0.0, 4, 20, &newer.o, &t3);
    check("unknown fields that are set give E_ARGUMENT", rc == THEBES_E_ARGUMENT && t3 == NULL);
    printf("  last error: %s\n", thebes_last_error());
    rc = thebes_tmatrix_new(shape, 0.05, 1.5, 0.0, THEBES_MAX_NMAX + 1, 20, NULL, &t3);
    check("nmax above THEBES_MAX_NMAX gives E_ARGUMENT", rc == THEBES_E_ARGUMENT && t3 == NULL);
    rc = thebes_tmatrix_new(shape, 0.05, NAN, 0.0, 4, 20, NULL, &t3);
    check("non-finite m gives E_ARGUMENT", rc == THEBES_E_ARGUMENT && t3 == NULL);
  }
  {
    /* shapes from the volume-equivalent radius and the aspect ratios, and an incidence without size */
    thebes_shape *s1 = NULL, *s2 = NULL;
    double rv1 = 0.0, rv2 = 0.0, rmax = 0.0;
    thebes_incidence unset_inc;
    rc = thebes_spheroid_new_rev(12.0, 3.0, &s1);
    rc = rc ? rc : thebes_shape_info(s1, NULL, NULL, NULL, &rmax, &rv1);
    check("spheroid from r_v and aspect", rc == THEBES_OK && fabs(rv1 - 12.0) < 1e-12 && fabs(rmax - 12.0*pow(3.0, 2.0/3.0)) < 1e-12);
    rc = thebes_nanorod_new_rev(10.0, 4.0, 1.0, &s2);
    rc = rc ? rc : thebes_shape_info(s2, NULL, NULL, NULL, NULL, &rv2);
    check("nanorod from r_v and aspect ratios", rc == THEBES_OK && fabs(rv2 - 10.0) < 1e-12);
    thebes_shape_free(s1);
    thebes_shape_free(s2);
    s2 = NULL;
    rc = thebes_nanorod_new(20.0, 30.0, 16.0, &s2);
    check("caps longer than half the rod give E_ARGUMENT", rc == THEBES_E_ARGUMENT && s2 == NULL);
    memset(&unset_inc, 0, sizeof unset_inc);
    rc = thebes_fixed(t, &unset_inc, q);
    check("incidence without size gives E_ARGUMENT", rc == THEBES_E_ARGUMENT);
  }
  {
    /* the log callback may call thebes_set_log */
    int calls = 0;
    thebes_tmatrix* t4 = NULL;
    thebes_set_log(relog, &calls);
    rc = thebes_tmatrix_new(shape, 0.05, 1.5, 0.0, 4, 20, NULL, &t4);
    thebes_set_log(NULL, NULL);
    check("log callback that calls thebes_set_log", rc == THEBES_OK && calls > 0);
    thebes_tmatrix_free(t4);
  }
  {
    /* a failing wavelength is named in the error */
    const double lw[2] = {600.0, -1.0}, nw[4] = {1.5, 0.0, 1.5, 0.0};
    double out2[2*THEBES_SPEC_NCOLS];
    rc = thebes_spectrum(shape, 2, lw, nw, 1.33, 4, 20, NULL, NULL, 0, out2);
    check("bad wavelength gives E_ARGUMENT", rc == THEBES_E_ARGUMENT);
    printf("  last error: %s\n", thebes_last_error());
  }
  {
    thebes_tmatrix* t2 = NULL;
    thebes_tmatrix_new(shape, 0.05, 1.5, 0.02, 10, 30, NULL, &t2);
    rc = thebes_surface_field(t2, NULL, 50, field);
    check("surface field without R gives E_STATE", rc == THEBES_E_STATE);
    {
      const double p = 100.0;
      double E[6];
      rc = thebes_field(t2, NULL, 1, &p, &p, &p, E, NULL);
      check("near field without R gives E_STATE", rc == THEBES_E_STATE);
    }
    {
      const thebes_incidence bad_inc = incidence(NAN, 0.0, 0.0);
      rc = thebes_fixed(t2, &bad_inc, q);
      check("bad incidence gives an error", rc != THEBES_OK);
    }
    printf("  last error: %s\n", thebes_last_error());
    thebes_tmatrix_free(t2);
  }

  thebes_tmatrix_free(t);
  thebes_shape_free(shape);
  printf("%s (%d failures)\n", failures ? "FAILED" : "ALL OK", failures);
  return failures ? 1 : 0;
}
