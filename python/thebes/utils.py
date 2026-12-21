"""Helpers on top of the compiled module: parameter conversion and full T-matrices."""
import numpy as np


def k_and_m(lambda_, n, n_host=1.0):
    """Wavenumber in the host, 2 pi n_host/lambda, and relative refractive index m = n/n_host."""
    lambda_ = np.asarray(lambda_, dtype=float)
    k = 2*np.pi*n_host/lambda_
    m = np.asarray(n, dtype=complex)/n_host
    return k, m


def tmatrix_nmp(tmatrix, kind="T"):
    """Full T-matrix in (n, m, p) ordering: p = 0 magnetic (M, TE), p = 1 electric (N, TM), n = 1..nmax, azimuthal order m = -n..n.

    Returns (T, n, m, p) with T of size [2P x 2P], P = nmax(nmax+2); entries for negative m use T^{-m} with the symmetry
    T^{-m}_{11,22} = T^{m}_{11,22} and T^{-m}_{12,21} = -T^{m}_{12,21} (Mishchenko 2002, Eq. 5.37).
    """
    nmax = tmatrix.nmax
    idx = [(n, m, p) for p in (0, 1) for n in range(1, nmax + 1) for m in range(-n, n + 1)]
    pos = {k: i for i, k in enumerate(idx)}
    T = np.zeros((len(idx), len(idx)), dtype=complex)
    for am in tmatrix.mvalues:
        M, nvec = tmatrix.matrix(am, kind)
        Nm = len(nvec)
        for sgn in ((1,) if am == 0 else (1, -1)):
            mm = sgn*am
            for bi, pi in ((0, 0), (1, 1)):
                for bj, pj in ((0, 0), (1, 1)):
                    blk = M[bi*Nm:(bi + 1)*Nm, bj*Nm:(bj + 1)*Nm]
                    fac = -1.0 if (sgn < 0 and pi != pj) else 1.0
                    for i, n in enumerate(nvec):
                        for j, nn in enumerate(nvec):
                            T[pos[(n, mm, pi)], pos[(nn, mm, pj)]] = fac*blk[i, j]
    n, m, p = (np.array(c) for c in zip(*idx))
    return T, n, m, p


def tmatrix_full(tmatrix, kind="T"):
    """Dictionary {m: (matrix, n values)} with the [[M11, M12], [M21, M22]] matrix of every computed azimuthal order m >= 0."""
    return {m: tmatrix.matrix(m, kind) for m in tmatrix.mvalues}
