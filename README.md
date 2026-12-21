# THEBES

**T-matrix for Homogeneous, Elongated Bodies via the Extended-boundary Solver**

THEBES computes the scattering and absorption of light by homogeneous particles that are axisymmetric and centrosymmetric (mirror-symmetric about their equatorial plane), such as spheroids and nanorods. It uses the T-matrix method with the extended boundary condition method (EBCM) [1, 2]. For spheroids it uses the numerically stable formulation of Somerville, Auguié and Le Ru [6, 7], the algorithm of their MATLAB code SMARTIES [8]; THEBES is an independent C++ reimplementation and extension of that algorithm, usable from Python, C++, C and Free Pascal/Lazarus.

## What it computes

- The T-matrix and the internal-field matrix R, in the vector spherical wave basis of Mishchenko et al. [3].
- Extinction, scattering and absorption efficiencies and cross-sections, and the albedo, for any direction and polarization of the incident plane wave and averaged over all particle orientations [3].
- Extinction, scattering and absorption of aligned or partially aligned particles (an axis direction with an angular spread) in a beam of any polarization given by its Stokes vector [3].
- The orientation-averaged scattering matrix, its expansion coefficients and the asymmetry parameter [3, 4].
- The electric field on the particle surface and its surface averages ⟨|E|²⟩, ⟨|E⊥|²⟩, ⟨|E∥|²⟩, ⟨|E|⟩ and ⟨|E|⁴⟩, used for surface-enhanced spectroscopies [8].
- The electric and magnetic near fields at any point inside or outside the particle, also close to elongated particles, where the usual multipole series of the scattered field fails [15, 16, 17].
- Spectra over many wavelengths, computed in parallel, with an automatic choice of the number of multipoles and quadrature points.
- Refractive indices and dielectric functions of gold [9], silver [10] and crystalline silicon [11].

## Shapes

| Shape | Parameters |
| --- | --- |
| `Spheroid(diameter, length)` | transverse `diameter` (along x and y) and `length` along the symmetry axis z; prolate if `length > diameter`, oblate if smaller, a sphere if equal |
| `Spheroid.from_rev(r_v, aspect)` | the same spheroid from its volume-equivalent radius `r_v` and its aspect ratio `aspect` = length/diameter (above 1 prolate, below 1 oblate) |
| `Nanorod(diameter, length, cap_height)` | cylinder of the given `diameter` closed by two half-spheroid caps of axial height `cap_height`, of total `length` (caps included); flat ends for 0, hemispheres for `cap_height = diameter/2` |
| `Nanorod.from_rev(r_v, aspect, cap_aspect)` | the same rod from its volume-equivalent radius `r_v`, its aspect ratio `aspect` = length/diameter and its cap aspect ratio `cap_aspect` = cap height/radius (0 flat, 1 hemispherical) |
| `Chebyshev(r0, eps, n)` | Chebyshev particle r(θ) = r0 (1 + eps cos nθ) [3], \|eps\| < 1, even `n` only (mirror symmetry) |
| `Chebyshev.from_rev(r_v, eps, n)` | the same particle from its volume-equivalent radius |

## Installation

Python 3.10 or later, from PyPI (wheels for Windows, Linux and macOS):

```
pip install thebes
```

or from the sources, with a C++17 compiler (CMake, Eigen and pybind11 are fetched by the build; on macOS, OpenMP needs `brew install libomp`):

```
pip install .
```

The C library (`thebes.dll`, `libthebes.so`, `libthebes.dylib`) with its header and the Free Pascal unit is attached to each [GitHub release](https://github.com/ovidiopr/thebes/releases) for Windows, Linux and macOS.

To build the C and C++ libraries and the tests, use CMake 3.20 or later and a C++17 compiler. Eigen 3.4 and Catch2 3 are used if installed and downloaded otherwise:

```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build
cmake --install build --prefix <directory>
```

| CMake option | Default | Effect |
| --- | --- | --- |
| `THEBES_BUILD_TESTS` | ON | tests and validation programs |
| `THEBES_BUILD_CAPI` | ON | dynamic library with the C API (`thebes.dll`, `libthebes.so`, `libthebes.dylib`) |
| `THEBES_BUILD_PYTHON` | OFF | Python module in `build/python/thebes` (needs pybind11) |
| `THEBES_USE_OPENMP` | ON | parallel spectra, scattering matrices and near fields |
| `THEBES_STATIC_CRT` | OFF | static MSVC runtime, for a self-contained DLL |
| `THEBES_DEV_WARNINGS` | OFF | stricter compiler warnings, treated as errors |

`ctest` runs the unit tests, the C API check, the Python tests (when the module is built and pytest is installed) and the programs that write the data of the validation figures; `ctest -LE validation` leaves out the last, which take about a minute.

The installation holds the C API library, the C and C++ headers, the static C++ library `thebes_core`, the Free Pascal unit and a CMake package. Other CMake projects use it with

```cmake
find_package(thebes 1 REQUIRED)
target_link_libraries(myprogram PRIVATE thebes::capi)  # C API; thebes::core for the C++ library (needs Eigen 3.4)
```

On Windows, `tools/build_msvc.bat <build_dir>` builds with the newest Visual Studio found.

Every change is built and tested with GCC and Clang on Linux, MSVC on Windows and Apple Clang on macOS, also under the address and undefined-behaviour sanitizers.

## Quick start

```python
import numpy as np
import thebes as tb

# gold spheroid, 30 x 90 nm, in water, at 650 nm
k, m = tb.k_and_m(650.0, tb.n_au(650.0), n_host=1.33)
inc = tb.Incidence(beta=np.pi/2)   # axis along x, wave along z, E along x
r = tb.fixed(tb.Spheroid(30, 90), k, m, nmax=30, nquad=90, incidence=inc)
print(r["fixed"]["Qext"], r["oa"]["Qext"])  # fixed orientation and orientation average

# gold nanorod with hemispherical caps, same size, 400-900 nm
lam = np.arange(400.0, 901.0, 5.0)
spec = tb.spectrum(tb.Nanorod(30, 90, 15), lam, tb.n_au(lam), n_host=1.33, nmax=15, nquad=80,
                   incidence=inc, options=tb.Options(delta=8))
```

`examples/thebes_tutorial.py` reproduces the tutorial of SMARTIES and plots a spectrum. The [user guide](docs/USER_GUIDE.md) describes every function, parameter and result.

## Notation, units and conventions

THEBES uses the notation of the Mie code scattnlay [12, 13] and of Bohren and Huffman [14]:

| Symbol | Meaning |
| --- | --- |
| `lambda` | wavelength in vacuum |
| `n`, `n_host` | refractive indices of the particle and of the host medium (real) |
| `k = 2π n_host/λ` | wavenumber in the host medium |
| `m = n/n_host` | relative refractive index |
| `nmax` | number of multipoles; `nquad` number of quadrature points per half range of θ |
| `Qext`, `Qsca`, `Qabs` | efficiencies, `Q = C/(π r_v²)` with `r_v` the radius of the sphere of equal volume |
| `Cext`, `Csca`, `Cabs`, `Albedo` | cross-sections (length units squared) and `Csca/Cext` |
| `g` | asymmetry parameter ⟨cos θ⟩ |
| `F11` … `F44` | elements of the orientation-averaged scattering matrix at the scattering angles `theta` |
| `anm`, `bnm`; `cnm`, `dnm` | scattered (electric, magnetic) and internal (magnetic, electric) expansion coefficients |
| `E2`, `E2perp`, `E2par`, `Eabs`, `E4` | surface averages ⟨\|E\|²⟩, ⟨\|E⊥\|²⟩, ⟨\|E∥\|²⟩, ⟨\|E\|⟩, ⟨\|E\|⁴⟩ |

- `tb.k_and_m(lambda_, n, n_host)` computes `k` and `m`; `tb.n_au`, `tb.n_ag` and `tb.n_si` give refractive indices for wavelengths in nm.
- Lengths share one unit, the unit of the wavelength.
- Time dependence exp(−iωt).
- The incident wave is described in the lab frame, as in scattnlay: it travels along +z with `E = cos(psi) x + sin(psi) y`, so `psi = 0` is E along x. The particle axis is at angle `beta` from the beam and azimuth `alpha` from x, as for aligned particles. Inside the code the T-matrix and its coefficients belong to the particle frame, where the symmetry axis is z.
- In T-matrix indices, `m` also denotes the azimuthal order of a multipole; the context tells them apart.

## Accuracy

For spheroids, results agree with the published MATLAB outputs of SMARTIES to 1e-13 and with Mie theory for spheres to 1e-14; nanorods agree with Mishchenko's T-matrix code for finite cylinders to about 1e-3. Details are in [docs/VALIDATION.md](docs/VALIDATION.md).

## Limitations

- Particles must be axisymmetric and mirror-symmetric about the equatorial plane.
- Nanorods and other non-spheroidal shapes converge more slowly than spheroids because of their edges, even in exact arithmetic, and lose precision when `nmax + delta` becomes large (typically 50 to 80). Keep `delta` small (about 8) for rods; a warning is issued when the orientation-averaged absorption becomes negative.
- For spheroids, size parameters k·r_max above about 40 exceed double precision; THEBES then stops with an error.
- Near fields close to the particle come from the field on its surface, so they are as accurate as the internal field: about 1e-4 of the largest field for spheroids, less for nanorods, whose T-matrix is itself less precise.
- On and close to the end caps of nanorods, near fields do not converge with nmax; within a few nm of a sharp tip, the default number of points of the surface integral is too small. Check such values by repeating the calculation with another nmax and more points.
- When every wavelength of a nanorod spectrum reaches the loss of precision, the automatic choice of nmax and nquad takes tens of seconds; a given nmax and nquad avoid it.
- Calculations use double precision only.
- T-matrix export to files is not available yet.

## Documentation

- [User guide](docs/USER_GUIDE.md): functions, parameters, results and advice on convergence.
- [Validation](docs/VALIDATION.md): comparisons with reference codes.
- [For SMARTIES users](docs/SMARTIES.md): equivalent functions and differences.
- [Making a release](docs/RELEASING.md): versions, CI and publishing.
- [Free Pascal/Lazarus](bindings/pascal/README.md) and [C API](include/thebes/thebes_c.h).
- [Changes](CHANGES.md) and [notice](NOTICE.md).

## Versions and compatibility

THEBES follows semantic versioning: within 1.x, programs built against the C API keep working with later libraries, and the Python and documented C++ interfaces keep their names and meaning (details in the [user guide](docs/USER_GUIDE.md#6-versions-and-compatibility)). Threads are described in the same guide.

## How to cite

If you use THEBES, please cite the software ([CITATION.cff](CITATION.cff); GitHub shows it under "Cite this repository") and the papers describing the method it implements: Somerville, Auguié and Le Ru [6, 7, 8], and Mishchenko [3, 4] for orientation-averaged quantities.

## References

1. P. C. Waterman, "Matrix formulation of electromagnetic scattering", Proc. IEEE **53**, 805–812 (1965). [doi:10.1109/PROC.1965.4058](https://doi.org/10.1109/PROC.1965.4058)
2. P. C. Waterman, "Symmetry, unitarity, and geometry in electromagnetic scattering", Phys. Rev. D **3**, 825–839 (1971). [doi:10.1103/PhysRevD.3.825](https://doi.org/10.1103/PhysRevD.3.825)
3. M. I. Mishchenko, L. D. Travis, A. A. Lacis, *Scattering, Absorption, and Emission of Light by Small Particles* (Cambridge University Press, Cambridge, 2002), ISBN 0-521-78252-X. Free copy at [NASA GISS](https://www.giss.nasa.gov/staff/mmishchenko/books/book_2.pdf).
4. M. I. Mishchenko, "Light scattering by randomly oriented axially symmetric particles", J. Opt. Soc. Am. A **8**, 871 (1991). [doi:10.1364/JOSAA.8.000871](https://doi.org/10.1364/JOSAA.8.000871)
5. W. R. C. Somerville, B. Auguié, E. C. Le Ru, "Severe loss of precision in calculations of T-matrix integrals", J. Quant. Spectrosc. Radiat. Transfer **113**, 524–535 (2012). [doi:10.1016/j.jqsrt.2012.01.007](https://doi.org/10.1016/j.jqsrt.2012.01.007)
6. W. R. C. Somerville, B. Auguié, E. C. Le Ru, "A new numerically stable implementation of the T-matrix method for electromagnetic scattering by spheroidal particles", J. Quant. Spectrosc. Radiat. Transfer **123**, 153–168 (2013). [doi:10.1016/j.jqsrt.2013.01.023](https://doi.org/10.1016/j.jqsrt.2013.01.023)
7. W. R. C. Somerville, B. Auguié, E. C. Le Ru, "Accurate and convergent T-matrix calculations of light scattering by spheroids", J. Quant. Spectrosc. Radiat. Transfer **160**, 29–35 (2015). [doi:10.1016/j.jqsrt.2015.03.020](https://doi.org/10.1016/j.jqsrt.2015.03.020)
8. W. R. C. Somerville, B. Auguié, E. C. Le Ru, "smarties: User-friendly codes for fast and accurate calculations of light scattering by spheroids", J. Quant. Spectrosc. Radiat. Transfer **174**, 39–55 (2016). [doi:10.1016/j.jqsrt.2016.01.005](https://doi.org/10.1016/j.jqsrt.2016.01.005)
9. P. G. Etchegoin, E. C. Le Ru, M. Meyer, "An analytic model for the optical properties of gold", J. Chem. Phys. **125**, 164705 (2006), [doi:10.1063/1.2360270](https://doi.org/10.1063/1.2360270); erratum J. Chem. Phys. **127**, 189901 (2007), [doi:10.1063/1.2802403](https://doi.org/10.1063/1.2802403).
10. E. C. Le Ru, P. G. Etchegoin, *Principles of Surface-Enhanced Raman Spectroscopy and Related Plasmonic Effects* (Elsevier, Amsterdam, 2009), ISBN 978-0-444-52779-0. [doi:10.1016/B978-0-444-52779-0.X0001-3](https://doi.org/10.1016/B978-0-444-52779-0.X0001-3)
11. D. E. Aspnes, A. A. Studna, "Dielectric functions and optical parameters of Si, Ge, GaP, GaAs, GaSb, InP, InAs, and InSb from 1.5 to 6.0 eV", Phys. Rev. B **27**, 985–1009 (1983). [doi:10.1103/PhysRevB.27.985](https://doi.org/10.1103/PhysRevB.27.985)
12. O. Peña, U. Pal, "Scattering of electromagnetic radiation by a multilayered sphere", Comput. Phys. Commun. **180**, 2348–2354 (2009). [doi:10.1016/j.cpc.2009.07.010](https://doi.org/10.1016/j.cpc.2009.07.010)
13. K. Ladutenko, U. Pal, A. Rivera, O. Peña-Rodríguez, "Mie calculation of electromagnetic near-field for a multilayered sphere", Comput. Phys. Commun. **214**, 225–230 (2017). [doi:10.1016/j.cpc.2017.01.017](https://doi.org/10.1016/j.cpc.2017.01.017)
14. C. F. Bohren, D. R. Huffman, *Absorption and Scattering of Light by Small Particles* (Wiley, New York, 1983; Wiley-VCH, 1998), ISBN 0-471-29340-7. [doi:10.1002/9783527618156](https://doi.org/10.1002/9783527618156)
15. B. Auguié, W. R. C. Somerville, S. Roache, E. C. Le Ru, "Numerical investigation of the Rayleigh hypothesis for electromagnetic scattering by a particle", J. Opt. **18**, 075007 (2016). [doi:10.1088/2040-8978/18/7/075007](https://doi.org/10.1088/2040-8978/18/7/075007)
16. J. A. Stratton, L. J. Chu, "Diffraction theory of electromagnetic waves", Phys. Rev. **56**, 99–107 (1939). [doi:10.1103/PhysRev.56.99](https://doi.org/10.1103/PhysRev.56.99)
17. J. D. Jackson, *Classical Electrodynamics*, 3rd ed. (Wiley, New York, 1999), Sec. 10.6, ISBN 978-0-471-30932-1.

## License

THEBES is free software, distributed under the GNU General Public License, version 3 or (at your option) any later version. See [LICENSE](LICENSE) and [NOTICE.md](NOTICE.md).
