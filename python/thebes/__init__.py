"""THEBES: T-matrix light scattering by axisymmetric, centrosymmetric particles (independent reimplementation and extension of the SMARTIES algorithm)."""
from ._core import (Algorithm, Chebyshev, FieldCoefficients, Incidence, Nanorod, Options, Orientation, Shape, Spheroid, Stokes, TMatrix, eps_ag,
                    eps_au, eps_si, estimate_error, estimate_error_range, estimate_nmax_nquad, estimate_nmax_nquad_range, fixed, n_ag, n_au, n_si, oriented_spectrum, scattering_matrix, set_num_threads,
                    spectrum, surface_field, tmatrix, version)
from .utils import k_and_m, tmatrix_full, tmatrix_nmp

__version__ = version()

__all__ = ["Algorithm", "Chebyshev", "FieldCoefficients", "Incidence", "Nanorod", "Options", "Orientation", "Shape", "Spheroid", "Stokes",
           "TMatrix", "eps_ag", "eps_au", "eps_si", "estimate_error", "estimate_error_range", "estimate_nmax_nquad", "estimate_nmax_nquad_range", "fixed", "k_and_m", "n_ag", "n_au", "n_si", "oriented_spectrum",
           "scattering_matrix", "set_num_threads", "spectrum", "surface_field", "tmatrix", "tmatrix_full", "tmatrix_nmp",
           "version"]
