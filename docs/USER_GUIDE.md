# THEBES user guide

This guide describes the Python interface. The C++ library in namespace `thebes` uses the same notation, with the functions `solve_t`, `solve_fixed`, `solve_surface_field` and `solve_t_spectrum`, `solve_fixed_spectrum`, `solve_surface_field_spectrum`; the C API is described in [thebes_c.h](../include/thebes/thebes_c.h), and the Free Pascal unit in [bindings/pascal](../bindings/pascal/README.md). Numbers in brackets refer to the references of the [README](../README.md#references).

THEBES uses the notation of the Mie code scattnlay [12, 13] and of Bohren and Huffman [14], so that results of both codes can be compared directly.

## 1. Describing the problem

A calculation needs a particle shape, the wavenumber `k` in the host medium and the relative refractive index `m` of the particle:

```python
import thebes as tb

shape = tb.Spheroid(30.0, 90.0)                          # diameter 30 (x, y), length 90 (z)
k, m = tb.k_and_m(650.0, tb.n_au(650.0), n_host=1.33)    # lambda, particle index n, host index n_host
```

`k = 2π n_host/λ` and `m = n/n_host`, with λ the wavelength in vacuum. All lengths (shape, wavelength) must be in the same unit.

### Shapes

| Shape | Description |
| --- | --- |
| `Spheroid(diameter, length)` | transverse diameter and length along the axis: prolate if `length > diameter`, oblate if smaller, sphere if equal |
| `Spheroid.from_rev(r_v, aspect)` | spheroid with volume-equivalent radius `r_v` and aspect ratio `aspect` = length/diameter |
| `Nanorod(diameter, length, cap_height)` | cylinder of the given diameter and total length (caps included), with half-spheroid caps of axial height `cap_height` (0 for flat ends, `diameter/2` for hemispheres) |
| `Nanorod.from_rev(r_v, aspect, cap_aspect)` | rod with volume-equivalent radius `r_v`, aspect ratio `aspect` = length/diameter and cap aspect ratio `cap_aspect` = cap height/radius (at most `aspect`) |
| `Chebyshev(r0, eps, n)` | r(θ) = r0 (1 + eps cos nθ) with \|eps\| < 1 and even n ≥ 2; odd n are rejected because they break the mirror symmetry |
| `Chebyshev.from_rev(r_v, eps, n)` | Chebyshev particle with volume-equivalent radius `r_v` |

Every shape has `r(theta)`, `drdt(theta)`, `volume`, `surface_area`, `r_max`, `r_min`, `r_v` (radius of the sphere of equal volume) and `is_spheroid`; spheroids also have `diameter`, `length` and `aspect`, and nanorods `diameter`, `length`, `cap_height`, `aspect`, `cap_aspect` and `corner_angle` (angle of the cylinder-cap junction). All lengths are full lengths except the cap height, measured from the end of the cylinder.

### Incident plane wave

```python
inc = tb.Incidence()                                   # wave along the axis, E along x (the default)
inc = tb.Incidence(beta=np.pi/2)                       # axis along x: E along the axis
inc = tb.Incidence(beta=np.pi/2, alpha=np.pi/2)        # axis along y: E across the axis
inc = tb.Incidence(beta, alpha, psi)                   # any axis and polarization (radians)
```

As in scattnlay, the wave travels along the +z axis of the lab frame and its electric field is `E = cos(psi) x + sin(psi) y`, so `psi = 0` is E along x and `psi = π/2` E along y. The symmetry axis of the particle points along `(sin β cos α, sin β sin α, cos β)`: `beta` is its angle to the beam (0 end-on, π/2 side-on) and `alpha` its azimuth from x, as in `Orientation`. The T-matrix is computed in the particle frame, whose z axis is the symmetry axis: it is the lab frame turned by `alpha` about z and then by `beta` about the new y axis, so the default is the lab frame itself. The expansion coefficients (`anm`, `bnm`, `cnm`, `dnm`) belong to that frame; cross sections, surface averages and near fields do not depend on it, and near fields are given at lab points in lab components.

| Lab frame | SMARTIES (particle frame) |
| --- | --- |
| `Incidence()` | `KzEx` |
| `Incidence(psi=π/2)` | `KzEy` |
| `Incidence(beta=π/2)` | `KxEz` (and `KyEz`, which gives the same results) |
| `Incidence(beta=π/2, alpha=π/2)` | `KxEy` (and `KyEx`) |

### Materials

`n_au`, `n_ag` and `n_si` give refractive indices, and `eps_au`, `eps_ag` and `eps_si` dielectric functions (ε = n²). All accept scalars or arrays of wavelengths in nm and use the exp(−iωt) convention, so absorbing materials have Im(n) > 0:

| Material | Model | Range |
| --- | --- | --- |
| gold | analytic model of Etchegoin et al. with the corrected parameters [9] | visible and near infrared |
| silver | Drude model of Le Ru and Etchegoin [10] | visible and near infrared |
| silicon | interpolation of the data of Aspnes and Studna [11] | 206.6–826.6 nm; NaN outside |

## 2. Functions

| Function | Returns |
| --- | --- |
| `tmatrix(shape, k, m, nmax, nquad, options=None)` | a `TMatrix` object |
| `fixed(shape, k, m, nmax, nquad, incidence=Incidence(), options=None)` | dictionary with fixed-orientation results |
| `surface_field(shape, k, m, nmax, nquad, incidence=Incidence(), nquad_field=360, options=None)` | dictionary with fixed-orientation results and surface fields |
| `spectrum(shape, lambda_, n, n_host=1, nmax=0, nquad=0, incidence=None, nquad_field=0, options=None)` | dictionary of arrays over wavelength |
| `oriented_spectrum(shape, lambda_, n, n_host=1, nmax=0, nquad=0, orientation=Orientation(), stokes=Stokes(), options=None)` | the same for aligned or partially aligned particles |
| `scattering_matrix(tmatrix, n_theta=181)` | dictionary with the orientation-averaged scattering matrix |
| `estimate_nmax_nquad(shape, k, m, accuracy=1e-8, options=None, nmax=0, nquad=0, full=False)` | `(nmax, nquad)` that converge ⟨Cext⟩ to `accuracy`, or the best that double precision allows; a given `nmax` or `nquad` is kept; `full=True` adds the estimated relative error |
| `estimate_nmax_nquad_range(shape, lambda_, n, n_host=1, accuracy=1e-8, options=None, nmax=0, nquad=0)` | `(nmax, nquad, err, note)`: one pair for a whole spectrum, with the worst estimated error and any warning |
| `set_num_threads(n)` | number of threads for spectra, scattering matrices and near fields, for calls from any thread (`n <= 0`: all processors) |

Parameters:

- `nmax`: number of multipoles of the T-matrix.
- `nquad`: number of quadrature points between 0 and π/2 for the surface integrals.
- `nquad_field`: number of points per half range for the surface fields.
- `n`: particle refractive index at each wavelength `lambda_`; `n_host`: refractive index of the host medium (real).
- In `spectrum`, `nmax <= 0` and `nquad <= 0` are chosen automatically, as `estimate_nmax_nquad_range` does, for a relative accuracy of 1e-8 in ⟨Cext⟩ or the best that double precision allows; one pair is used for every wavelength, a value you give is never changed, and the values used are returned with the estimated error (`auto_error`). Without `incidence` only orientation averages are computed; `nquad_field > 0` adds surface fields. Wavelengths are computed in parallel.

### Options

```python
opts = tb.Options(get_r=False, delta=0, nb=0, mvalues=[], symmetric_t=False, algorithm=tb.Algorithm.Auto, log=None)
```

| Option | Meaning |
| --- | --- |
| `get_r` | also compute R, needed for internal coefficients and surface fields (set automatically by `surface_field`) |
| `delta` | extra multipoles used for the surface integrals (`nmax + delta`); a negative value estimates it |
| `nb` | number of terms for the Bessel-function products of spheroids; 0 estimates it |
| `mvalues` | azimuthal orders m to compute; empty means 0..nmax |
| `symmetric_t` | impose the reciprocity of T, taking its more accurate elements [7] |
| `algorithm` | `Auto` (spheroid algorithm for spheroids, generic otherwise), `Spheroid` or `Generic` |
| `log` | function receiving progress messages and warnings, for example `print` |

### Efficiencies and cross-sections

Results for a fixed orientation (`fixed`) and for the orientation average (`oa`) are dictionaries with:

| Key | Meaning |
| --- | --- |
| `Qext`, `Qsca`, `Qabs` | efficiencies `C/(π r_v²)`, with `r_v` the radius of the sphere of equal volume |
| `Albedo` | single-scattering albedo `Csca/Cext` |
| `Cext`, `Csca`, `Cabs` | cross-sections, in length units squared |

Efficiencies refer to the volume-equivalent sphere, so that particles of the same volume can be compared; for a sphere they are the usual Mie efficiencies.

### T-matrix

`TMatrix` has `oa`, `k`, `m`, `nmax`, `nquad`, `shape`, `delta`, `nq` (multipoles used for the integrals), `nb`, `mvalues`, `has_r`, and the methods:

- `matrix(m, kind="T")`: the matrix `[[M11, M12], [M21, M22]]` for the azimuthal order m ≥ 0 (`kind="R"` for the internal-field matrix) and the orders n of each block. Superscript 1 refers to magnetic (TE) and 2 to electric (TM) multipoles [6].
- `fixed(incidence=Incidence())` and `surface_field(incidence=Incidence(), nquad_field=360)`: the same results as the functions of the same name, without solving again.
- `near_field(incidence, x, y, z)`: the near field at the points (x, y, z) of the lab frame; needs `get_r` (see below).

`tmatrix_nmp(tmatrix, kind="T")` gives the full matrix in (n, m, p) order with p = 0 magnetic and p = 1 electric, including negative m, and `tmatrix_full(tmatrix)` a dictionary by m.

### Expansion coefficients

`fixed` and `surface_field` return `coefficients` (in the particle frame, z along the symmetry axis), with the coefficients of the incident (`ainc`, `binc`), scattered (`anm`, `bnm`) and, if R was computed, internal (`cnm`, `dnm`) fields. They follow Bohren and Huffman [14]: `a` and `d` multiply the electric (TM) vector spherical harmonics N, and `b` and `c` the magnetic (TE) ones M. Each is an array of length nmax(nmax + 2) ordered by p = n(n + 1) + m − 1, for n = 1..nmax and m = −n..n, in the normalization of Mishchenko et al. [3]. For a sphere, the T-matrix diagonal relates to the Mie coefficients of scattnlay as T¹¹ₙ = −bₙ and T²²ₙ = −aₙ.

### Surface fields

`surface_field` also returns, on the surface points `theta` and `r`:

| Key | Content |
| --- | --- |
| `Er`, `Etheta`, `Ephi` | field components just outside the surface, by azimuthal order (rows m = −nmax..nmax), so that E = Σₘ Eₘ e^{imφ} |
| `intensity_phi0` | \|E\|² along θ at φ = 0 and φ = π/2 |
| `area` | surface area |
| `E2`, `E2perp`, `E2par` | surface averages of \|E\|², of its normal part and of its tangential part |
| `Eabs`, `E4` | surface averages of \|E\| and of \|E\|⁴ |

Fields are relative to an incident field of unit amplitude.

### Near fields

`TMatrix.near_field(incidence, x, y, z)` returns, for arrays of lab coordinates in the units of the shape (origin at the particle centre, the beam along z):

| Key | Content |
| --- | --- |
| `E` | electric field, complex array [n × 3] with the lab x, y and z components |
| `H` | magnetic field in units of E0/Z, with Z the impedance of the host medium, so that \|H\| = 1 for the incident wave |
| `inside` | True for the points inside the particle |

Inside the particle the field is the internal field; outside, the incident plus the scattered field. For |E| = 1 in the incident wave, the time-averaged Poynting vector relative to that of the incident wave is Re(E × H*). The T-matrix must have been computed with `Options(get_r=True)`.

Far from the particle the scattered field is given by its multipole series. Close to a non-spherical particle that series may converge slowly or not at all (the Rayleigh hypothesis [15]), so the scattered field there is obtained from the field on the particle surface through the Stratton–Chu integrals [16, 17]. The result is continuous across the two regions and accurate to about 1e-4 of the largest field for spheroids; nanorods are limited by the precision of their T-matrix, so check that the map does not change when nmax is increased. Points close to the particle take longer, in proportion to nmax².

```python
t = tb.tmatrix(tb.Spheroid(30, 90), k, m, 30, 90, tb.Options(get_r=True))
x = np.linspace(-60, 60, 121)
X, Z = np.meshgrid(x, x)
nf = t.near_field(tb.Incidence(beta=np.pi/2), X.ravel(), 0*X.ravel(), Z.ravel())  # axis along x, E along x
E2 = (abs(nf["E"])**2).sum(axis=1).reshape(X.shape)  # |E|^2 in the xz plane (lab frame)
```

### Aligned and partially aligned particles

The beam travels along the lab z axis, and the lab x axis is the polarization reference.

```python
o = tb.Orientation(beta=np.pi/2, alpha=0.0, spread=0.0)  # axis along x
s = tb.Stokes(1, 1, 0, 0)                                  # linear polarization along x
r = t.oriented(o, s)                                       # t from tb.tmatrix, all m up to nmax
spec = tb.oriented_spectrum(tb.Nanorod(20, 60, 10), lam, tb.n_au(lam), 1.33, orientation=o, stokes=s)
```

- `Orientation(beta, alpha, spread, n_gamma=16, n_psi=24)`: `beta` is the angle between the particle axis and the beam, `alpha` the azimuth of the axis measured from x, and `spread` the angular width of a von Mises–Fisher distribution of the axis around that direction (κ = 1/spread², 0 for a perfectly aligned particle); angles in radians. `n_gamma` × `n_psi` axis directions are averaged when `spread > 0`.
- `Stokes(I, Q, U, V)`: Q > 0 is linear polarization along x, U > 0 along +45°, V = −2 Im(E_x E_y*). Unpolarized light is `Stokes(1, 0, 0, 0)`; Q² + U² + V² ≤ I² is required.
- `TMatrix.oriented` returns `Qext`, `Qsca`, `Qabs`, `Albedo`, `Cext`, `Csca`, `Cabs` and the lists `Kext`, `Ksca`, `Kabs`, with C = K0 + K1 Q/I + K2 U/I + K3 V/I, so one call gives the result for every polarization. K3 is zero for the mirror-symmetric shapes of THEBES.
- `oriented_spectrum` returns the same columns as `spectrum` with an incidence: the results for the beam without suffix and the orientation averages with `_oa`.

Both use the same T-matrix as the orientation average; the beam is solved for two polarizations at each axis direction. In the C API: `thebes_tmatrix_oriented` and `thebes_spectrum_oriented` with a `thebes_orientation` (filled first with `thebes_orientation_default`) and `stokes[4]`; Chebyshev particles with `thebes_chebyshev_new` and `thebes_chebyshev_new_rev`.

### Spectra

`spectrum` returns `lambda`; `Qext_oa`, `Qsca_oa`, `Qabs_oa`, `Albedo_oa`, `Cext_oa`, `Csca_oa`, `Cabs_oa`; with `incidence`, the same quantities without the `_oa` suffix for the fixed orientation; with `nquad_field > 0`, `E2`, `E2perp`, `E2par`, `Eabs` and `E4`; and the values `nmax`, `nquad`, `delta`, `nq` and `nb` that were used.

### Scattering matrix

`scattering_matrix` returns the scattering angles `theta` (degrees, from 0 to 180), `F11`, `F22`, `F33`, `F44`, `F12`, `F34`, the expansion coefficients `alpha1`…`alpha4`, `beta1`, `beta2` and the asymmetry parameter `g`. The normalization is that of Mishchenko et al. [3]: the average of F11 over all directions is 1. The signs of F12 and F34 follow Bohren and Huffman [14].

## 3. Choosing nmax, nquad and delta

Two errors limit the choice of nmax for non-spherical particles. Too few multipoles truncate the series; too many lose precision, because the integrals combine Bessel functions at the tip and at the waist of the particle, whose ratio grows roughly as (r_max/r_min)^(2n). Between the two there is a window of good values, which narrows as the aspect ratio grows: for a gold spheroid computed with the generic algorithm at 800 nm, ⟨Cext⟩ is accurate to about 5e-5 for nmax 11 to 14 at aspect ratio 10, and to about 2e-3 for nmax 10 to 12 at aspect ratio 20. Below the window the results can look stable and still be wrong, which is why a lower nmax often seems to converge better.

The automatic choice (`estimate_nmax_nquad`, `estimate_nmax_nquad_range` and `spectrum` with `nmax` or `nquad` set to 0) works as follows:

- nmax is never smaller than Wiscombe's number of terms for x = k·r_max: x + 4 x^(1/3) + 1 for x ≤ 8, x + 4.05 x^(1/3) + 2 up to 4200, x + 4 x^(1/3) + 2 above (W. J. Wiscombe, "Improved Mie scattering algorithms", Appl. Opt. **19**, 1505–1509, 1980, [doi:10.1364/AO.19.001505](https://doi.org/10.1364/AO.19.001505)). This rules out the stable but wrong values of small nmax.
- Spheroids and nanorods (length ≥ diameter) first try empirical formulas, fitted to about 400 scans (aspect ratios 0.1–20, caps 0–1, x = k·r_max up to about 30, dielectrics with |m| 1.3–4, gold and silver from 350 to 1500 nm). With |m| the modulus of the relative index, e = max(aspect, 1/aspect) and a = length/diameter of a rod:
  - spheroids, nmax = c0 + c1 (|m| x)^(1/2) + c2 |m| x ln e + c3 Re(m) x, rounded up, with (c0, c1, c2, c3) = (4.29, 3.87, 0.499, −0.417) for x ≤ 4 and (−11.5, 9.36, 0.27, −0.318) for x > 4, blended linearly over 3 < x < 5. It reaches an error of 1e-8 in 90 % of the fitted cases;
  - nanorods, nmax = 32 − 9.85 ln a + 2.21 cap_aspect + 2.86 x^(1/3), rounded up: the typical order at which double precision stops the convergence, which depends mostly on the aspect ratio and hardly on size;
  - both, nquad = 6.37 nmax^0.4 e^0.688 (rods: e = a), rounded up, and never below the smallest nquad of the scan;
  - nmax is never below the Wiscombe value. The pair is accepted if ⟨Cext⟩ (azimuthal orders 0 and 1) changes by no more than the accuracy from nmax to nmax + 4 and from nquad to 1.5 nquad; for nanorods the limit is the larger of the accuracy and the error a rod can reach, estimated as 10^(−6.35 + 0.897 ln a − 0.511 cap_aspect + 0.976 ln|m| + 1.91 x^(1/3)). The larger of the two changes is the estimated error. Otherwise nmax is scanned as below. The check costs three calculations of the T-matrix for m = 0 and 1.
  - On cases left out of the fit, 96 % of the spheroids passed the check, all of them with a true error below 1e-8, and 70 % of the nanorods, with a median true error of 2e-5 (about half of them within three times the best error the scan reaches); with the scans of those that failed included, the choice was about 4–5 times faster. `empirical_nmax` and `empirical_nquad` (C++) give the formulas.
- Otherwise, and for Chebyshev particles, nmax grows one order at a time. At each order nquad grows by 50 % until ⟨Cext⟩ (azimuthal orders 0 and 1) changes by less than the accuracy, or stops improving at the round-off floor; nquad never decreases with nmax.
- The estimated error at an order is the largest change of ⟨Cext⟩ over the next four orders, or the remaining change with nquad if larger. On spheroids, compared with the spheroid algorithm, it was never smaller than the true error.
- The scan stops when nquad no longer converges (loss of precision); that order is discarded.
- The smallest nmax whose error is within a factor 2 of the best, or reaches the accuracy, is chosen. If the best error is above 0.5, no nmax is returned: the particle is beyond double precision at that wavelength, and nmax must be set by hand.
- For a spectrum, the formulas are tried at the shortest, middle and longest wavelengths and at the largest k·|m|; if every check passes, the largest nmax and nquad are used everywhere. Otherwise the scans at the shortest, middle and longest wavelengths and at the largest k·|m| are combined, and the nmax with the smallest worst-case error is used everywhere. The scans advance together, one order at a time; when one of them ends with a usable result, the others stop at the orders that its last candidate needs, since only orders present in every scan can be chosen. The choice is the same as with complete scans, at a fraction of the cost for nanorods (a 201-point gold nanorod spectrum: 0.2 s instead of 37 s). When every wavelength runs into the loss of precision, the scans still go to large nmax and nquad and take tens of seconds.
- A given nmax (or nquad) is always kept; only the other is chosen.
- For values you give, `estimate_error(shape, k, m, nmax, nquad)` (`estimate_error_range` for a spectrum, `thebes_estimate_error` in C and Free Pascal) gives a quick estimate of the relative error of ⟨Cext⟩: the larger relative change to nmax + 4 and to 1.5 nquad, two more T-matrices for the azimuthal orders 0 and 1 per wavelength (for a spectrum, the worst of the estimation wavelengths). Where truncation dominates it is close to the true error (on spheroids, within a factor 3 above the Wiscombe value); where nmax + 4 has already lost precision it is much larger than the true error, which errs on the safe side. It cannot see the stable but wrong values below the window, so it also returns the Wiscombe value: an nmax below it deserves a warning whatever the estimate says.

Typical results for gold nanorods (radius 10 nm, hemispherical caps, water): aspect ratio 2, about 1e-8 with nmax 30; 4 to 6, 1e-3 to 1e-2; 10 to 20, 1e-2 to 1e-1, and no usable nmax near 1500 nm for aspect ratios of 15 and more.

The loss of precision is only part of the reason. The multipole series of a nanorod converges slowly and oscillates even in exact arithmetic, because the curvature of its surface jumps where the caps meet the cylinder: computed with about 64 digits, ⟨Cext⟩ of a gold rod of aspect ratio 4 at 800 nm still changes by 1e-4 to 1e-3 every four orders between nmax 44 and 64, and that of a rod of aspect ratio 10 by about 1e-3 between 36 and 44. Increasing nmax therefore does not make nanorods much more accurate, whatever the precision.

Other advice:

- Rods need many quadrature points: the end caps receive at least a quarter of them, and aspect ratios of 20 need 600 to 1400.
- `delta` only shifts the multipoles used for P and Q: ⟨Cext⟩ depends on nmax + delta, so `delta = 0` is the best default and a larger `delta` is equivalent to a larger nmax.
- For spheroids, the spheroid algorithm (the default) avoids the loss of precision; size parameters k·r_max above about 40 exceed double precision and stop with an error.
- Near fields away from the ends of a particle converge with the same nmax as ⟨Cext⟩. On and close to the caps of a rod they do not converge with nmax at all, and for spheroids the surface integral needs more points than the default within a few nm of a sharp tip: check such values by repeating the calculation with nmax − 2.

## 4. Free Pascal, C and C++

The C API (`thebes.dll`, `libthebes.so`, `libthebes.dylib`) exposes shapes, T-matrices, efficiencies and cross-sections (also for aligned particles), expansion coefficients, surface averages, scattering matrices, spectra and material data, with integer error codes and the message of the last error. `THEBES_VERSION_STRING` and `THEBES_ABI_VERSION` in the header, and `thebes_version()` and `thebes_abi_version()` in the library, tell whether both match; the structures with a `size` field (`thebes_options`, `thebes_incidence`, `thebes_orientation`) are filled with their `_default` function first. Results are returned in arrays indexed by named constants such as `THEBES_QEXT` and `THEBES_E2`. The Free Pascal unit loads the library at run time; see [its README](../bindings/pascal/README.md). The C++ library `thebes_core` is used through the headers in `include/thebes`.

## 5. Threads

- Spectra, orientation-averaged scattering matrices, near fields at many points and the automatic choice of nmax for a spectrum run in parallel with OpenMP. `set_num_threads(n)` (`thebes_set_num_threads` in C) sets the number of threads for every later call from any thread; 0 uses all processors.
- Different shapes, T-matrices and results may be used from different threads at the same time; one object should not be changed by one thread while another uses it. The C API keeps the message of the last error separately for each thread.
- Log messages (`Options.log` in Python and C++, `thebes_set_log` in C) can come from the thread that runs a calculation or from its worker threads; the C API passes them one at a time. A graphical program should forward them to its main thread instead of touching its windows from the callback.
- Long calculations block the calling thread: run them in a worker thread in a graphical program. Python releases the global interpreter lock during the calculation.

## 6. Versions and compatibility

THEBES follows semantic versioning. Within the 1.x series:

- **C API** (`thebes_c.h`): programs built against 1.x run with any later 1.x library (binary interface `THEBES_ABI_VERSION` = 1, the soname of the library). New functions, constants and structure fields may be added; fields are added at the end of the structures with a `size` field, which is why those structures must be filled by their `_default` function. A program built for a newer version that uses a field an older library does not know gets `THEBES_E_ARGUMENT` instead of a silent default.
- **Python** (`import thebes`): functions, arguments and result keys keep their names and meaning; new ones may be added.
- **C++** (`thebes::core`): the declarations in `solve.hpp`, `geometry.hpp`, `incident.hpp`, `orientation.hpp`, `fields.hpp`, `scattering_matrix.hpp`, `cross_sections.hpp`, `materials.hpp`, `parallel.hpp`, `types.hpp` and `version.hpp` are kept source compatible, except that deriving new shapes from `Shape` is not supported: its virtual functions may change; the other headers are internal and may change. The static library has no binary compatibility guarantee: rebuild programs that use it.
- **Results** can change in the last digits when an algorithm improves, and the automatic nmax and nquad can change when the convergence criteria improve; such changes are listed in [CHANGES.md](../CHANGES.md).
