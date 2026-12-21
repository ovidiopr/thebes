# Finite-cylinder references from pytmatrix 0.3.2 (Mishchenko's code, needs numpy<2); broadside incidence, h = KxEy, v = KxEz
import subprocess, sys

ONE = """
import sys, numpy as np
from pytmatrix.tmatrix import Scatterer
from pytmatrix import tmatrix_aux as ta, scatter
rev, ar, mr, mi, pol, dd, nd = sys.argv[1:8]
s = Scatterer(radius=float(rev), wavelength=2*np.pi, m=complex(float(mr), float(mi)), axis_ratio=float(ar), shape=Scatterer.SHAPE_CYLINDER, ddelt=float(dd), ndgs=int(nd))
s.set_geometry(ta.geom_horiz_forw)
print('RES,%.17g,%.17g,%d' % (scatter.ext_xsect(s, h_pol=(pol == 'h')), scatter.sca_xsect(s, h_pol=(pol == 'h')), getattr(s, 'nmax', -1)))
"""

rows = []
for rev in (1.0, 2.0):
    for ar in (0.5, 2.0):
        for m in (1.5 + 0.02j, 1.3 + 0.5j):
            for pol in "hv":
                # tightest ddelt that converges; each case runs in its own process because the Fortran STOPs on failure
                for dd, nd in ((1e-6, 8), (1e-6, 4), (1e-5, 8), (1e-5, 4), (1e-4, 4), (1e-3, 4)):
                    out = subprocess.run([sys.executable, "-c", ONE, str(rev), str(ar), str(m.real), str(m.imag), pol, str(dd), str(nd)], capture_output=True, text=True).stdout
                    res = [l for l in out.splitlines() if l.startswith("RES")]
                    if res:
                        ce, cs, nmax = res[0].split(",")[1:]
                        rows.append((rev, ar, m.real, m.imag, pol, dd, nd, float(ce), float(cs), float(nmax)))
                        break
with open("pytmatrix_cylinder.csv", "w") as f:
    f.write("r_ev,DoverL,m_re,m_im,pol,ddelt,ndgs,Cext,Csca,nmax\n")
    for r in rows:
        f.write("%g,%g,%.17g,%.17g,%s,%g,%d,%.17g,%.17g,%g\n" % r)
