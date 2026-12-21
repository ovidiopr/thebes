# Notice

THEBES (T-matrix for Homogeneous, Elongated Bodies via the Extended-boundary Solver) is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version. It is distributed in the hope that it will be useful, but without any warranty; see [LICENSE](LICENSE).

## Methods

THEBES implements published methods:

- the T-matrix/extended boundary condition method of Waterman;
- for spheroids, the numerically stable formulation of W. R. C. Somerville, B. Auguié and E. C. Le Ru (J. Quant. Spectrosc. Radiat. Transfer 123, 153–168, 2013), which is also the algorithm of their MATLAB code SMARTIES (https://github.com/nano-optics/smarties);
- for orientation averages and the scattering matrix, the formalism of M. I. Mishchenko (J. Opt. Soc. Am. A 8, 871, 1991, and Mishchenko, Travis and Lacis, Scattering, Absorption, and Emission of Light by Small Particles, Cambridge University Press, 2002).

Full references are listed in the [README](README.md#references).

## Third-party code and data

- The Riccati–Bessel functions are adapted from scattnlay (O. Peña-Rodríguez et al., https://github.com/ovidiopr/scattnlay, GPL-3.0-or-later), with accuracy fixes.
- The silicon dielectric function interpolates the data of D. E. Aspnes and A. A. Studna (Phys. Rev. B 27, 985–1009, 1983); the gold and silver models are those of P. G. Etchegoin, E. C. Le Ru and M. Meyer (J. Chem. Phys. 125, 164705, 2006, and erratum 127, 189901, 2007) and of E. C. Le Ru and P. G. Etchegoin (Principles of Surface-Enhanced Raman Spectroscopy, Elsevier, 2009).
- The tests compare THEBES with numbers printed by SMARTIES (MATLAB and Octave outputs distributed with SMARTIES), with scattnlay and miepython for spheres, and with pytmatrix (https://github.com/jleinonen/pytmatrix), which wraps Mishchenko's Fortran T-matrix code, for finite cylinders.
- Linear algebra uses Eigen; tests use Catch2; the Python module uses pybind11.
