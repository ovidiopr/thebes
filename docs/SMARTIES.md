# THEBES for SMARTIES users

THEBES implements the same method as SMARTIES [8] (the numerically stable T-matrix algorithm for spheroids of Somerville, Auguié and Le Ru [6, 7]) and gives the same results to about 1e-13 for spheroids (see [VALIDATION.md](VALIDATION.md)). Its code is an independent reimplementation; this page helps users of SMARTIES find the equivalent functions. Numbers in brackets refer to the references of the [README](../README.md#references).

## Equivalent functions (Python)

| SMARTIES | THEBES |
| --- | --- |
| `slvForT` | `tmatrix` |
| `slvForFixed` | `fixed` |
| `slvForSurfaceField` | `surface_field` |
| `slvForTSpectrum`, `slvForFixedSpectrum`, `slvForSurfaceFieldSpectrum` | `spectrum` (without `incidence`, with `incidence`, with `nquad_field`) |
| `pstScatteringMatrixOA` | `scattering_matrix` |
| `pstGetThetaDepFieldIntensity` | `intensity_phi0` in the result of `surface_field` |
| `pstGetNearField` | `TMatrix.near_field` (lab-frame points and components) |
| `expand_tmat`, `rvhGetFullMatrix` | `tmatrix_nmp`, `tmatrix_full`, `TMatrix.matrix` |
| `epsAu`, `epsAg`, `epsSi` | `eps_au`, `eps_ag`, `eps_si`; refractive indices with `n_au`, `n_ag`, `n_si` |

## Notation

THEBES follows the notation of scattnlay [12, 13] and Bohren and Huffman [14] instead of that of SMARTIES:

| SMARTIES | THEBES |
| --- | --- |
| `stParams.a`, `stParams.c` (semi-axes) | `Spheroid(2*a, 2*c)` (diameter and length) |
| `k1` (wavevector in the medium) | `k` |
| `s` (relative refractive index) | `m` |
| `epsilon1`, `epsilon2` (dielectric functions) | `n_host`, `n` (refractive indices); `k_and_m` gives `k` and `m` |
| `N`, `nNbTheta`, `nNbThetaPst` | `nmax`, `nquad`, `nquad_field` |
| `Delta`, `NQ`, `NB` | `delta`, `nq`, `nb` |
| `sIncType`; `thetap`, `phip`, `alphap` (particle frame) | `Incidence(beta, alpha, psi)` in the lab frame: `KzEx` is `Incidence()`, `KzEy` is `Incidence(psi=π/2)`, `KxEz` is `Incidence(beta=π/2)` and `KxEy` is `Incidence(beta=π/2, alpha=π/2)` (see the user guide) |
| `bGetR`, `bGetSymmetricT`, `absmvec`, `bOutput` | `Options(get_r, symmetric_t, mvalues, log=print)` |
| incident `a`, `b`; scattered `p`, `q`; internal `c`, `d` | incident `ainc`, `binc`; scattered `anm`, `bnm`; internal `cnm`, `dnm` |
| `Cext`, `Csca`, `Cabs` | the same, plus the efficiencies `Qext`, `Qsca`, `Qabs` and `Albedo` |
| `MLocAve`, `MLocPerpAve`, `MLocParaAve`, `EAve`, `F0E4Ave` | `E2`, `E2perp`, `E2par`, `Eabs`, `E4` |
| `AsymP`, `thetadeg` | `g`, `theta` (degrees) |

In SMARTIES, `a` and `c` are the coefficients of the magnetic (M) waves and `b` and `d` of the electric (N) waves; THEBES uses the convention of Bohren and Huffman, in which `a` and `d` multiply N and `b` and `c` multiply M. SMARTIES' `p` is THEBES' `bnm` and its `q` is `anm`; incident `a` is `binc` and `b` is `ainc`; internal `c` and `d` keep their names. The values are the same; only the names change.

## Differences

- **Other shapes.** Nanorods (cylinders with flat or half-spheroid caps) and Chebyshev particles with even n are available, with the general EBCM formulation for non-spheroidal shapes. Spheroids and nanorods can also be given by their volume-equivalent radius and aspect ratios.
- **Aligned particles.** Cross-sections of aligned and partially aligned particles (an axis direction with an angular spread) in a beam of any polarization given by its Stokes vector.
- **Lab frame.** The incident wave travels along z with its polarization angle measured from x, and the particle axis is given by two angles, as in scattnlay; SMARTIES described the incidence in the particle frame.
- **Near fields close to elongated particles.** Near the surface, the scattered field is obtained from the surface field through the Stratton–Chu integrals, where the multipole series of `pstGetNearField` diverges (Rayleigh hypothesis [15]).
- **Automatic nmax and nquad.** `estimate_nmax_nquad` chooses them, and so does `spectrum` when they are 0. The estimates of nmax, delta, nb and nquad use their own convergence criteria, so the values chosen can differ slightly from those of SMARTIES while the results agree within the requested accuracy.
- **Efficiencies.** Results include `Qext`, `Qsca` and `Qabs`, relative to the cross-section of the sphere of equal volume.
- **Average of |E|.** `Eabs` is the surface average of |E|. SMARTIES averaged the magnitude of each Fourier component in φ separately, which differs from ⟨|E|⟩ when several m contribute (for a 30 × 90 nm gold spheroid at 650 nm: 6.37 against 6.55).
- **Silicon.** `eps_si` covers the range of the data of Aspnes and Studna [11], 206.6–826.6 nm, and returns NaN outside; SMARTIES extended the last value up to 1200 nm.
- **Large spheroids.** When a size parameter is too large for the spheroid algorithm in double precision (k·r_max above about 40), THEBES stops with an error instead of continuing with inaccurate Bessel-function products.
- **Not available.** T-matrix export to text or HDF5 files (`exportTmatrix`, `tmatrix_hdf5`) and plotting.
