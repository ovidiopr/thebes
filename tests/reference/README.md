# Validation reference data

| File | Content | Source |
|---|---|---|
| `smarties_cases.csv` | Parameters of the four SMARTIES example cases F1, F2, T1, T2, with the names of the SMARTIES scripts (a, c, k1 = k, s = m, N = nmax, nNbTheta = nquad, Delta, NB, incidence) | SMARTIES example scripts |
| `smarties_printed.csv` | Values printed by the MATLAB and Octave runs bundled with SMARTIES (`Scripts/MatlabOutput`, `Scripts/OctaveOutput`): cross-sections, surface-field averages (with SMARTIES names: MLocAve = E2, MLocPerpAve = E2perp, F0E4Ave = E4), and nq/nb chosen by the estimators | SMARTIES commit bbfd7f7 |
| `mie_cross_sections.csv` | Sphere cross-sections for 4 cases (radius r, wavenumber k, relative index m), from scattnlay and miepython | computed |
| `mie_coefficients.csv` | Mie coefficients a_n, b_n (n = 1..60) for the same 4 spheres, from scattnlay | computed |
| `mie_scattering_matrix.csv` | Scattering matrix of two spheres at 181 angles, from scattnlay (`tools/make_mie_scatmat_reference.py`) | computed |
| `mie_near_field.csv` | E and H (times Z0) of two spheres at 216 points inside and outside, incidence along z with E along x, from scattnlay (`tools/make_near_field_reference.py`) | computed |
| `pytmatrix_cylinder.csv` | Cross-sections of finite cylinders, 16 cases, from pytmatrix (`tools/make_pytmatrix_reference.py`) | computed |
| `pytmatrix_chebyshev.csv` | Cross-sections of Chebyshev particles (n = 2 and 4, eps = ±0.1), 8 cases and two polarizations, from Mishchenko's code in the sources of pytmatrix 0.3.3 (`tools/make_chebyshev_reference.py`) | computed |
| `highprec_generic.csv` | ⟨Cext⟩ (azimuthal orders 0 and 1) of gold-like rods of aspect ratio 4 and 10 and a spheroid of aspect ratio 10, from the generic algorithm in 212-bit arithmetic (`tools/make_highprec_reference.py`, mpmath) | computed |
| `scatmat_regression.csv` | Orientation-averaged scattering matrix of two spheroids and a rod at 91 angles, from THEBES 0.2.0 | regression |
| `lowlevel/` | Riccati-Bessel functions psi and zeta, angular functions, Gauss-Legendre nodes and incident coefficients (binc, ainc) at 120 digits (`tools/make_lowlevel_reference.py`) | computed |

Notes:

- The printed MATLAB and Octave values differ by 2e-16 to 7e-14 (relative), which sets the platform noise floor; C++ tests use 1e-12 unless stated.
- No solver change was made in SMARTIES after v1.1 (2016), so the bundled outputs remain valid for the current code.
- Case F2 comes from the page `ScriptSolveForNearField.html`, the former name of `ScriptSolveForSurfaceField`.
- Case T2 estimates delta and nb (Delta = -1, NB = -1 in `smarties_cases.csv`); the printed run used nq = 83 and nb = 83.
- Sphere cases: S1 Au r = 20 nm at 650 nm in water (SMARTIES `epsAu`), S2 x = 5 and S3 x = 20 with m = 1.5+0.02i, S4 x = 3 with m = 3.5+0.01i.
- The two Mie codes agree to 2e-16..9e-15 in Csca and 2e-13..6e-12 in Cext.

## Optional element-wise references

`tools/dump_reference.m` exports from SMARTIES itself (MATLAB or Octave):
geometry and quadrature, angular functions, F+/x Bessel products, full P, Q, R matrices for m = 0, 1, 2, N, full T matrices for all m, field coefficients, fixed and orientation-averaged cross-sections, surface fields (case B) and the orientation-averaged scattering matrix (case A).

Cases: A = prolate dielectric (a = 1, c = 10, k = 1, m = 1.5+0.02i, nmax = 30), B = oblate Au (a = 45, c = 15, 650 nm, water, nmax = 40), C = prolate Au (a = 10, c = 50, 650 nm, water, nmax = 40); all with nquad = 120.

Run it once and copy the output folders A, B, C into `tests/reference/matlab/`; the tests that need them are skipped when the folder is missing.
