# Mie scattering-matrix references (Bohren-Huffman signs, Mishchenko normalization) with scattnlay
import numpy as np, pandas as pd
from scattnlay import scattnlay as snl

theta = np.linspace(0, np.pi, 181)
cases = [("S2_x5_m1.5", 5.0, 1.0, 1.5 + 0.02j)]
rows = []
for name, r, k, m in cases:
    _, _, Qs, _, _, _, g, _, S1, S2 = snl(np.array([k*r]), np.array([m]), theta)
    f = 2*np.pi/(k**2*Qs*np.pi*r**2)
    F11 = f*(abs(S1)**2 + abs(S2)**2)
    F12 = f*(abs(S2)**2 - abs(S1)**2)
    F33 = f*2*np.real(S2*np.conj(S1))
    F34 = -f*2*np.imag(S1*np.conj(S2))
    for i, t in enumerate(theta):
        rows.append((name, r, k, m.real, m.imag, np.degrees(t), F11[i], F12[i], F33[i], F34[i], g))
cols = ["case", "r", "k", "m_re", "m_im", "theta_deg", "F11", "F12", "F33", "F34", "g"]
print(pd.DataFrame(rows, columns=cols).head())
# the committed file also holds case S1_Au_r20_650nm_water (first 181 rows), built the same way
