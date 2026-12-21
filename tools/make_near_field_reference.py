# Mie near-field references (incidence along z, E along x, E0 = 1) with scattnlay; H is multiplied by Z0 = c mu0 as used by scattnlay
import numpy as np
from scattnlay import fieldnlay

Z0 = 2.99792458e8*4e-7*np.pi
cases = [("D_x2.5_m1.5", 1.0, 2.5, 1.5 + 0.1j), ("M_x1.3_m0.15+3.2i", 1.0, 1.3, 0.15 + 3.2j)]
rng = np.random.default_rng(2026)
u = rng.normal(size=(12, 3))
u /= np.linalg.norm(u, axis=1)[:, None]
scales = [0.5, 0.95, 1.001, 1.01, 1.05, 1.2, 1.45, 2.0, 4.0]
rows = []
for name, r, k, m in cases:
    for s in scales:
        p = u*r*s
        _, E, H = fieldnlay(np.array([k*r]), np.array([m]), k*p[:, 0], k*p[:, 1], k*p[:, 2])
        E, H = np.asarray(E), np.asarray(H)*Z0
        for i in range(len(p)):
            rows.append([name, r, k, m.real, m.imag, *p[i], *np.c_[E[i].real, E[i].imag].ravel(), *np.c_[H[i].real, H[i].imag].ravel()])
cols = ["case", "r", "k", "m_re", "m_im", "x", "y", "z"] + [f"{f}{c}_{p}" for f in "EH" for c in "xyz" for p in ("re", "im")]
with open("tests/reference/mie_near_field.csv", "w") as fh:
    fh.write(",".join(cols) + "\n")
    for row in rows:
        fh.write(",".join([row[0]] + [repr(float(v)) for v in row[1:]]) + "\n")
print(len(rows), "rows")
