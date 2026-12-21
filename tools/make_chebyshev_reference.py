# Chebyshev-particle references from Mishchenko's code (ampld.lp.f, ampld.par.f and lpd.f of pytmatrix 0.3.3, in the current folder; needs gfortran); broadside incidence, h = KxEy, v = KxEz
import subprocess, sys

DRIVER = """
program chebyshev
  implicit none
  double precision :: axi, lam, mrr, mri, eps, ddelt, pi, cext(2), csca(2), th, ph, wgt, z(4,4)
  double precision :: gx(64), gw(64), p0, p1, p2, dp, xx
  complex*16 :: s(2,2)
  integer :: np, ndgs, nmax, i, j, k, it
  character(len=64) :: arg
  pi = acos(-1d0)
  lam = 2d0*pi
  call get_command_argument(1, arg); read(arg, *) axi
  call get_command_argument(2, arg); read(arg, *) eps
  call get_command_argument(3, arg); read(arg, *) np
  call get_command_argument(4, arg); read(arg, *) mrr
  call get_command_argument(5, arg); read(arg, *) mri
  call get_command_argument(6, arg); read(arg, *) ddelt
  call get_command_argument(7, arg); read(arg, *) ndgs
  call calctmat(axi, 1d0, lam, mrr, mri, eps, np, ddelt, ndgs, nmax)
  call calcampl(nmax, lam, 90d0, 90d0, 0d0, 0d0, 0d0, 0d0, s, z)
  cext(1) = 2d0*lam*aimag(s(2,2))
  cext(2) = 2d0*lam*aimag(s(1,1))
  ! Gauss-Legendre nodes in cos(theta), trapezoid rule in phi
  do i = 1, 64
    xx = cos(pi*(i - 0.25d0)/64.5d0)
    do it = 1, 100
      p0 = 1d0; p1 = xx
      do k = 2, 64
        p2 = ((2*k - 1)*xx*p1 - (k - 1)*p0)/k; p0 = p1; p1 = p2
      end do
      dp = 64*(xx*p1 - p0)/(xx*xx - 1d0)
      xx = xx - p1/dp
    end do
    gx(i) = xx; gw(i) = 2d0/((1d0 - xx*xx)*dp*dp)
  end do
  csca = 0d0
  do i = 1, 64
    th = acos(gx(i))*180d0/pi
    do j = 0, 127
      ph = j*360d0/128d0
      call calcampl(nmax, lam, 90d0, th, 0d0, ph, 0d0, 0d0, s, z)
      wgt = gw(i)*2d0*pi/128d0
      csca(1) = csca(1) + wgt*(z(1,1) - z(1,2))
      csca(2) = csca(2) + wgt*(z(1,1) + z(1,2))
    end do
  end do
  write(*, '(A,4(",",ES25.17),",",I0)') 'RES', cext(1), csca(1), cext(2), csca(2), nmax
end program
"""

open("chebyshev_driver.f90", "w").write(DRIVER)
subprocess.run(["gfortran", "-O2", "-std=legacy", "-o", "chebyshev_driver", "chebyshev_driver.f90", "ampld.lp.f", "lpd.f"], check=True)
rows = []
for rev in (1.0, 2.0):
    for n, eps in ((2, 0.1), (4, -0.1)):
        for m in (1.5 + 0.02j, 1.3 + 0.5j):
            # tightest ddelt that converges (1e-6 can stop too early for n = 4); each case runs in its own process because the Fortran STOPs on failure
            for dd, nd in ((1e-10, 8), (1e-9, 8), (1e-8, 8), (1e-7, 8), (1e-6, 8), (1e-5, 4)):
                out = subprocess.run(["./chebyshev_driver", str(rev), str(eps), str(n), str(m.real), str(m.imag), str(dd), str(nd)],
                                     capture_output=True, text=True).stdout
                res = [l for l in out.splitlines() if l.startswith("RES")]
                if res:
                    ceh, csh, cev, csv, nmax = res[0].split(",")[1:]
                    rows.append((rev, eps, n, m.real, m.imag, "h", dd, nd, float(ceh), float(csh), int(nmax)))
                    rows.append((rev, eps, n, m.real, m.imag, "v", dd, nd, float(cev), float(csv), int(nmax)))
                    break
with open("pytmatrix_chebyshev.csv", "w") as f:
    f.write("r_ev,eps,n,m_re,m_im,pol,ddelt,ndgs,Cext,Csca,nmax\n")
    for r in rows:
        f.write("%g,%g,%d,%.17g,%.17g,%s,%g,%d,%.17g,%.17g,%d\n" % r)
