"""Generate high-precision references for the low-level unit tests (run from the repository root)."""
import os
import numpy as np
import mpmath as mp

OUT = os.path.join("tests", "reference", "lowlevel")
os.makedirs(OUT, exist_ok=True)


def riccati_bessel():
    """psi_n(z) = z j_n(z) and zeta_n(z) = z h1_n(z) at 120 digits."""
    zs = [0.001, 0.01, 0.1, 0.5, 1.0, 5.0, 20.0, 100.0,
          15 + 0.2j, 0.0714 + 1.6062j, 2.38 + 53.54j, 20 + 0.5j, 0.05 + 40j, 3.0 + 3.0j]
    rows = []
    with mp.workdps(120):
        for z in zs:
            nmax = 40 if abs(z) < 1 else int(abs(z)) + 40
            zz = mp.mpc(z)
            f = mp.sqrt(mp.pi*zz/2)
            for n in range(nmax + 1):
                nu = n + mp.mpf(1)/2
                p = complex(f*mp.besselj(nu, zz))
                x = complex(f*mp.hankel1(nu, zz))
                rows.append((complex(z).real, complex(z).imag, nmax, n, p.real, p.imag, x.real, x.imag))
    np.savetxt(os.path.join(OUT, "riccati_bessel.csv"), np.array(rows), delimiter=",", fmt="%.17g",
               header="z_re,z_im,nmax,n,psi_re,psi_im,zeta_re,zeta_im", comments="")


def angular():
    """Normalized d^n_{0m}, pi_nm, tau_nm (Mishchenko 2002, no Condon-Shortley phase) from exact Legendre coefficients."""
    from fractions import Fraction
    from math import comb, factorial
    mp.mp.dps = 50

    def legendre_coeffs(n):
        c = [Fraction(0)]*(n + 1)
        for k in range(n // 2 + 1):
            c[n - 2*k] = Fraction((-1) ** k*comb(n, k)*comb(2*n - 2*k, n), 2 ** n)
        return c

    def deriv(c, times):
        for _ in range(times):
            c = [c[i]*i for i in range(1, len(c))] or [Fraction(0)]
        return c

    def peval(c, x):
        return mp.fsum(mp.mpf(ci.numerator)/ci.denominator*x ** i for i, ci in enumerate(c))

    thetas = ["1e-6", "0.1", "0.7", "1.2", "pi/2", "2.0", "3.0", "pi-1e-4"]
    nmax = 25
    rows = []
    for ts in thetas:
        th = mp.pi/2 if ts == "pi/2" else (mp.pi - mp.mpf("1e-4") if ts == "pi-1e-4" else mp.mpf(ts))
        x, s = mp.cos(th), mp.sin(th)
        for n in range(1, nmax + 1):
            pn = legendre_coeffs(n)
            for m in range(0, n + 1):
                fac = mp.sqrt(mp.mpf(factorial(n - m))/factorial(n + m))
                q = deriv(pn, m)
                qp = deriv(q, 1)
                qv, qpv = peval(q, x), peval(qp, x)
                d = fac*s ** m*qv
                tau = fac*(-s ** (m + 1)*qpv + (m*x*s ** (m - 1)*qv if m > 0 else 0))
                piv = fac*m*s ** (m - 1)*qv if m > 0 else mp.mpf(0)
                rows.append((float(th), n, m, float(piv), float(tau), float(d)))
    np.savetxt(os.path.join(OUT, "angular.csv"), np.array(rows), delimiter=",", fmt="%.17g",
               header="theta,n,m,pi,tau,d", comments="")


def incident():
    """Incident coefficients from Mishchenko 2002 Eqs. C.57-C.58 using the exact angular references."""
    ang = np.loadtxt(os.path.join(OUT, "angular.csv"), delimiter=",", skiprows=1)
    cases = [("general", 1.2, 0.4, 0.9), ("KxEz", float(mp.pi/2), 0.0, float(mp.pi))]
    nmax = 25
    rows = []
    for name, thp, php, alp in cases:
        sel = ang[np.isclose(ang[:, 0], thp, rtol=0, atol=1e-15)]
        for n in range(1, nmax + 1):
            factn = (1j ** n)*np.sqrt(4*np.pi*(2*n + 1)/(n*(n + 1)))
            for m in range(-n, n + 1):
                r = sel[(sel[:, 1] == n) & (sel[:, 2] == abs(m))][0]
                pi_, tau = r[3], r[4]
                if m < 0:
                    pi_, tau = (-1) ** (abs(m) + 1)*pi_, (-1) ** abs(m)*tau
                dbar = factn*(-(-1) ** abs(m)*np.exp(-1j*m*php))
                a = dbar*(np.cos(alp)*1j*pi_ + np.sin(alp)*tau)
                b = dbar*(1j*np.cos(alp)*tau + np.sin(alp)*pi_)
                rows.append((thp, php, alp, n, m, a.real, a.imag, b.real, b.imag))
    np.savetxt(os.path.join(OUT, "incident.csv"), np.array(rows), delimiter=",", fmt="%.17g",
               header="theta_inc,phi_inc,alpha_pol,n,m,binc_re,binc_im,ainc_re,ainc_im", comments="")


def gauss_legendre():
    """Gauss-Legendre nodes and weights from numpy (independent algorithm)."""
    rows = []
    for n in [2, 5, 20, 50, 121, 240, 500]:
        x, w = np.polynomial.legendre.leggauss(n)
        for xi, wi in zip(x, w):
            rows.append((n, xi, wi))
    np.savetxt(os.path.join(OUT, "gauss_legendre.csv"), np.array(rows), delimiter=",", fmt="%.17g",
               header="n,x,w", comments="")


if __name__ == "__main__":
    import sys
    if "--skip-rb" not in sys.argv:
        riccati_bessel()
    angular()
    incident()
    gauss_legendre()
