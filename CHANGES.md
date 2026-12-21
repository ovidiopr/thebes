# Changes

## 1.0.0 (2026-12-21)

First public release. THEBES computes the T-matrix, cross-sections and efficiencies (fixed, orientation-averaged and for aligned or partially aligned particles), expansion coefficients, surface fields and their averages, near fields inside and outside the particle, the orientation-averaged scattering matrix and spectra of spheroids, nanorods and Chebyshev particles, with an automatic choice of nmax and nquad, from Python, C++, C and Free Pascal. Validation against SMARTIES, Mie theory and Mishchenko's code is described in [docs/VALIDATION.md](docs/VALIDATION.md), and the compatibility promised within 1.x in the [user guide](docs/USER_GUIDE.md#6-versions-and-compatibility).

### Changes from the development version 0.3

- The C API is frozen for 1.x. `thebes_c.h` defines `THEBES_VERSION_MAJOR`, `THEBES_VERSION_MINOR`, `THEBES_VERSION_PATCH`, `THEBES_VERSION_STRING` and `THEBES_ABI_VERSION`; the build takes the version from there, and `thebes_abi_version()` returns the binary interface of the library (also its soname). The Free Pascal unit refuses a library with another binary interface; every entry point is now required.
- `thebes_options` and `thebes_orientation` begin with a `size` field, set by `thebes_options_default` and the new `thebes_orientation_default`, so that later versions can add fields; a structure without it, or with fields unknown to the library set, gives `THEBES_E_ARGUMENT`.
- All integers of the C API are `int32_t`.
- `thebes_set_num_threads` and Python's `set_num_threads` apply to calls from any thread (they used to affect only the calling thread, so a setting made in a GUI thread was ignored by a worker thread).
- The log callback runs outside the internal lock and may call `thebes_set_log`.
- Errors in spectra name the wavelength. Non-finite k, m, wavelengths or indices, and nmax above 400 or nquad above 20000 (`THEBES_MAX_NMAX`, `THEBES_MAX_NQUAD`), are refused before any calculation.
- Shapes take full lengths and can be given by their volume-equivalent radius and aspect ratios: `Spheroid(diameter, length)` and the new `Spheroid.from_rev(r_v, aspect)` with aspect = length/diameter (above 1 prolate, below 1 oblate); `Nanorod(diameter, length, cap_height)` with the total length, and `Nanorod.from_rev(r_v, aspect, cap_aspect)` with aspect = length/diameter and cap_aspect = cap height/radius. The same in C (`thebes_spheroid_new`, the new `thebes_spheroid_new_rev`, `thebes_nanorod_new`, `thebes_nanorod_new_rev`) and Free Pascal. Programs written for 0.3 must double the spheroid semi-axes and the nanorod radius and half-length, and give the inverse of the former `d_over_l`.
- `thebes_incidence` also begins with a `size` field, set by the new `thebes_incidence_default`; NULL is still the default incidence.
- `upstream_commit()` is gone; the SMARTIES version used for validation is given in the documentation.
- Packaging: wheels for Windows, Linux (x86-64, ARM) and macOS (Apple silicon, Intel; macOS 15 or later) on PyPI, and the C library for the same systems on each GitHub release, built and published by GitHub Actions (see [docs/RELEASING.md](docs/RELEASING.md)); every change is tested on the same systems and under sanitizers. Python 3.10 or later.
- `cmake --install` installs the C and C++ libraries, all headers, the Free Pascal unit and a CMake package (`find_package(thebes)`, targets `thebes::capi` and `thebes::core`).
- Automatic spectra advance the nmax scans of the estimation wavelengths together and stop them at the orders that can be chosen: the same nmax and nquad as before, much faster for nanorods (a 201-point gold nanorod spectrum: 0.2 s instead of 37 s).
- The automatic nmax and nquad of spheroids and nanorods come first from empirical formulas (`empirical_nmax`, `empirical_nquad`), fitted to about 400 scans like Wiscombe's for spheres, and are accepted when ⟨Cext⟩ changes by no more than the accuracy (nanorods: the error they can reach) at nmax + 4 and 1.5 nquad; otherwise nmax is scanned as before. The choice is several times faster and can differ from that of 0.3 (see the [user guide](docs/USER_GUIDE.md#3-choosing-nmax-nquad-and-delta)).
- `estimate_error` and `estimate_error_range` (C: `thebes_estimate_error`) give a quick estimate of the error of ⟨Cext⟩ for given nmax and nquad, from the change to nmax + 4 and to 1.5 nquad, with the Wiscombe value.
- `ctest` also runs the Python tests and the validation programs (label `validation`); `THEBES_DEV_WARNINGS=ON` turns on stricter warnings as errors, used by CI on Linux and macOS.
- A downloaded Eigen is pinned to the commit of release 3.4.0; Catch2 is downloaded when not installed. `tools/build_msvc.bat` finds the newest Visual Studio.
- Results no longer depend on the processor: the build does not contract multiplications and additions into fused multiply-adds, which changed the last digits on Apple silicon and ARM Linux, and with them some automatic choices (nb).
- New validation: Chebyshev particles against Mishchenko's code, and the generic algorithm for rods and spheroids against the same calculation in 212-bit arithmetic.
- Deriving new shapes from `Shape` is not part of the C++ interface.

## Development versions (not published)

### 0.3.0

- The incident wave is given in the lab frame, as in scattnlay: it travels along +z with E = cos(psi) x + sin(psi) y, and the particle axis is at angle beta from the beam and azimuth alpha from x, as for aligned particles. This replaces the incidence strings (`"KxEz"` …) and the particle-frame angles (theta_inc, phi_inc, alpha_pol): `Incidence(beta, alpha, psi)` in C++ and Python (`Incident` is gone), `thebes_incidence` in C, used by `thebes_fixed`, `thebes_coefficients`, `thebes_surface_field`, `thebes_field` and `thebes_spectrum` (`thebes_fixed_angles` is gone). Near fields take lab points and return lab components. The default (beta = alpha = psi = 0) is the former `KzEx`. Expansion coefficients stay in the particle frame. The aligned-particle code uses the same particle frame, so fixed and aligned results agree.
- Notation of scattnlay and Bohren and Huffman throughout, in C++, C, Python and Free Pascal: wavenumber `k`, relative refractive index `m`, `nmax`, `nquad`, `delta`, `nb`, coefficients `anm`, `bnm`, `cnm`, `dnm`, surface averages `E2`, `E2perp`, `E2par`, `Eabs`, `E4`, asymmetry parameter `g`. Programs written for 0.2 must be updated (see the user guide and [SMARTIES.md](docs/SMARTIES.md)).
- Inputs are refractive indices (`n`, `n_host`) instead of dielectric functions; `n_au`, `n_ag` and `n_si` give them for the built-in materials.
- Results include the efficiencies `Qext`, `Qsca`, `Qabs` (relative to the volume-equivalent sphere) and the albedo.
- Python: `tmatrix`, `fixed`, `surface_field` and a single `spectrum` replace the `solve_*` functions; `estimate_nmax_nquad` and `set_num_threads` are new, and a `TMatrix` computes fixed-orientation results and surface fields without solving again.
- C API: results are returned in arrays indexed by named constants (`THEBES_QEXT` … `THEBES_CABS`, `THEBES_E2` … `THEBES_E4`); `thebes_tmatrix_new` replaces `thebes_solve_t`; `thebes_estimate_nmax_nquad`, `thebes_coefficients`, `thebes_index` and `thebes_set_num_threads` are new.
- Fixed-orientation spectra with an automatic nmax now use all azimuthal orders (only m = 0 was used for incidences away from the symmetry axis).
- THEBES is now an independent implementation of the published methods and is distributed under the GPL-3.0-or-later license.
- Spectra choose nmax, nquad and delta with new convergence criteria. For nanorods, which cannot reach 1e-8 in double precision, they return the best nmax and report the precision reached instead of failing.
- The average of |E| (`Eabs`) is now the true surface average (it was the average of the magnitude of each Fourier component in φ).
- `eps_si` returns NaN above 826.6 nm, the end of the Aspnes and Studna data; it was a constant extrapolation up to 1200 nm.
- Spheroids too large for double precision (k·r_max above about 40) stop with an error instead of returning invalid numbers.
- The orientation-averaged scattering matrix runs in parallel.
- Builds and passes all tests on Linux with GCC.
- Aligned and partially aligned particles in a beam of any polarization (Stokes vector), and Chebyshev particles with even n, ported from the `oriented` branch to the new notation: `Orientation`, `Stokes`, `TMatrix.oriented`, `oriented_spectrum` and `Chebyshev` in Python; `thebes_tmatrix_oriented`, `thebes_spectrum_oriented`, `thebes_chebyshev_new` and `thebes_chebyshev_new_rev` in C and Free Pascal. The Free Pascal unit loads these and `thebes_field` as optional entries, as ScatterLab does, and refuses a library that still exports `thebes_fixed_angles` (particle-frame incidence).
- Automatic nmax and nquad rewritten. nmax is at least Wiscombe's number of terms for x = k·r_max (no longer x·|m|), grows order by order with nquad converged at each order, and stops at the loss of precision; the estimate returns the best nmax with its estimated error instead of failing, and fails only beyond double precision (error above 0.5). Gold nanorods of aspect ratio 4 and more, for which it always failed, now get one. A given nmax or nquad is kept. Spectra use one nmax chosen over the whole range (shortest, middle and longest wavelengths and the largest k|m|). New: `thebes_estimate_nmax_nquad_err` and `thebes_estimate_nmax_nquad_range` (C, optional in Free Pascal), `estimate_nmax_nquad(..., full=True)`, `estimate_nmax_nquad_range` and `auto_error` in spectra (Python).
- Piecewise quadrature: each smooth segment receives at least 1/(2 × segments) of the points, so the end caps of elongated rods are resolved; an aspect-ratio-20 rod now converges with about 400 points instead of 1600.
- Near fields: `TMatrix.near_field` (Python), `near_field` (C++) and `thebes_field` (C and Free Pascal) give E and H at any point inside or outside the particle, also close to elongated particles.

### 0.2.0

- About twice as fast per wavelength.
- Spectra choose N and nNbTheta automatically when they are 0; the C API adds `thebes_estimate_n_and_nt`.

### 0.1.0

- First version: T-matrix of spheroids with the stable algorithm of Somerville, Auguié and Le Ru, nanorods with the general EBCM formulation, fixed-orientation and orientation-averaged cross-sections, surface fields, orientation-averaged scattering matrix, gold, silver and silicon dielectric functions, parallel spectra, C API, Free Pascal and Python interfaces.
