# Validation

THEBES is checked against independent results on every build (C++ tests, C and Python checks). The table lists the largest relative differences found with version 1.0.0. Numbers in brackets refer to the references of the [README](../README.md#references).

| Check | Reference | Largest difference |
| --- | --- | --- |
| Cross-sections, fixed orientation and orientation-averaged, in four cases: gold prolate and oblate spheroids, and a dielectric prolate spheroid of aspect ratio 10 with nmax = 30 and 50 | outputs printed by the MATLAB code SMARTIES [8] (commit bbfd7f7 of github.com/nano-optics/smarties) | 8.8e-14 (MATLAB and Octave differ by 6.6e-14) |
| Surface averages ⟨\|E\|²⟩, ⟨\|E⊥\|²⟩, ⟨\|E\|⁴⟩ of a gold spheroid | SMARTIES [8] | 2.3e-15 |
| Cross-sections of four spheres (gold, dielectric, x up to 20) | Mie theory, scattnlay [12, 13] | 8.0e-15 |
| T-matrix of a sphere (diagonal and zero elsewhere) | Mie coefficients, scattnlay | below 1e-12 |
| Orientation-averaged scattering matrix of a sphere | Mie theory, scattnlay | 3.3e-15 of the largest F11 |
| Orientation-averaged scattering matrix of two spheroids and a rod | values of version 0.2.0 | below 1e-12 of the largest F11 |
| Cross-sections of finite cylinders, 16 cases | Mishchenko's T-matrix code through pytmatrix [18] | 1.3e-3 |
| Cross-sections of Chebyshev particles (n = 2 and 4, ε = ±0.1, r_v = 1 and 2, two refractive indices and two polarizations) | Mishchenko's T-matrix code from the sources of pytmatrix [18] | 1.4e-7 |
| ⟨Cext⟩ of gold-like rods of aspect ratio 4 and 10 and a spheroid of aspect ratio 10 with the generic algorithm, at multipole orders where double precision still holds | the same calculation in 212-bit (about 64-digit) arithmetic | 8.2e-10 |
| Surface average ⟨\|E\|⟩ | direct average over θ and φ | below 1e-12 |
| Energy conservation of a lossless rod and reciprocity of T | exact relations | below 1e-11 and 1e-6 |
| Near fields E and H of a dielectric and a gold-like sphere, at 216 points from half the radius to four radii, 0.1 % of the radius from the surface included | Mie theory, scattnlay [12, 13] | 3.8e-5 of the largest field |
| Near fields of three spheroids (prolate and oblate, aspect ratio 2) beyond 1.7 times the largest radius, from the surface field and from the multipole series | each other | below 1e-5 of the largest field |
| Near field for m = 1, inside, close to and far from a spheroid | incident plane wave | below 1e-6 |
| Aligned spheroid with the axis along or across the beam and linear polarization along x or y | SMARTIES incidences `KxEz`, `KxEy`, `KzEx` | below 1e-12 |
| Lab-frame incidence (β, α, ψ): wave along the axis | SMARTIES `KzEx`, `KzEy` coefficients | below 1e-14 |
| Lab-frame incidence, side-on axes turned about the beam | SMARTIES `KxEz`, `KxEy` cross sections | below 1e-13 |
| Lab-frame incidence with ψ = 0, π/2, ±π/4 at four axis directions | aligned particle with Q = ±1, U = ±1 | below 1e-12 |
| Near field for m = 1 at four axis directions and polarizations | plane wave along z with E at ψ from x | below 1e-5 |
| Near field when the axis and the polarization turn together about the beam | the turned field | below 1e-9 |
| Lab-frame near field of a sphere for two axis directions | each other | below 1e-9 |
| Aligned particles: unpolarized beam, +45° polarization, circular dichroism | mean of x and y; x polarization with the axis turned by −45°; K3 = 0 | below 1e-12 |
| Very broad orientation distribution (κ = 1e-16), three Stokes vectors | analytic orientation average | below 1e-9 |
| Undeformed Chebyshev particle (eps = 0) with the generic solver | sphere with the spheroid algorithm | below 1e-9 |
| Volume of a Chebyshev particle | midpoint rule with 200 000 points | below 1e-9 |

The MATLAB and Octave outputs are those distributed with SMARTIES. The sphere references were computed with scattnlay and checked against miepython; the cylinder references with pytmatrix, which wraps Mishchenko's Fortran code. The scripts that generate them are in `tools/`, and the data in `tests/reference/`.

## References of this page

18. J. Leinonen, "High-level interface to T-matrix scattering calculations: architecture, capabilities and limitations", Opt. Express **22**, 1655 (2014). [doi:10.1364/OE.22.001655](https://doi.org/10.1364/OE.22.001655)
