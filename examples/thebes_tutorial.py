"""Reproduces SMARTIES ScriptTutorial and ScriptSolveForTSpectrum with thebes and adds a gold nanorod; writes python_tutorial.png."""
import sys
import time

import matplotlib.pyplot as plt
import numpy as np

import thebes as tb

# Axis along the lab x axis, wave along z, E along x: the SMARTIES incidence KxEz
KXEZ = tb.Incidence(beta=np.pi/2, alpha=0.0, psi=0.0)

# MATLAB values printed by ScriptTutorial (Scripts/MatlabOutput/ScriptTutorial.html)
MATLAB = {"<Cext>": 18.73773216630968, "<Csca>": 16.60120453291472, "<Cabs>": 2.136527633394955,
          "Cext": 25.506059713694384, "Csca": 23.011763940346192, "Cabs": 2.494295773348192}


def tutorial():
    """Prolate spheroid h = 10, xmax = 10, m = 1.5+0.02i, nmax = 50, delta estimated, axis along x and E along x (KxEz in SMARTIES; ScriptTutorial)."""
    k, c = 1.0, 10.0  # c: semi-axis along the symmetry axis
    shape = tb.Spheroid(c/5, 2*c)
    opts = tb.Options(delta=-1, nb=-1, symmetric_t=True, log=lambda msg: print("  ", msg))
    t0 = time.perf_counter()
    r = tb.surface_field(shape, k, 1.5 + 0.02j, 50, 120, KXEZ, 360, opts)
    print(f"ScriptTutorial: {time.perf_counter() - t0:.2f} s")
    ours = {"<Cext>": r["oa"]["Cext"], "<Csca>": r["oa"]["Csca"], "<Cabs>": r["oa"]["Cabs"],
            "Cext": r["fixed"]["Cext"], "Csca": r["fixed"]["Csca"], "Cabs": r["fixed"]["Cabs"]}
    for key, v in ours.items():
        print(f"  {key:7s} {v:.15g}  MATLAB {MATLAB[key]:.15g}  rel. err. {abs(v/MATLAB[key] - 1):.1e}")
    print(f"  <|E|^2> = {r['E2']:.6g}, <|E|^4> = {r['E4']:.6g}, Qext = {r['fixed']['Qext']:.6g}")
    return r, ours


def spectrum():
    """Gold spheroid 30 x 90 nm in water, 400-900 nm (ScriptSolveForTSpectrum) and a rod with hemispherical caps of the same extent."""
    lam = np.arange(400.0, 901.0, 5.0)
    n = tb.n_au(lam)
    t0 = time.perf_counter()
    sph = tb.spectrum(tb.Spheroid(30.0, 90.0), lam, n, 1.33, 15, 40, KXEZ)
    t1 = time.perf_counter()
    rod = tb.spectrum(tb.Nanorod(30.0, 90.0, 15.0), lam, n, 1.33, 15, 80, KXEZ,
                      options=tb.Options(delta=8, algorithm=tb.Algorithm.Generic))
    t2 = time.perf_counter()
    print(f"Spectra ({lam.size} wavelengths): spheroid {t1 - t0:.2f} s, nanorod {t2 - t1:.2f} s")
    return lam, sph, rod


def main(out="python_tutorial.png"):
    r, ours = tutorial()
    lam, sph, rod = spectrum()
    fig, ax = plt.subplots(1, 3, figsize=(14, 4.3))
    a = ax[0]
    th = np.degrees(r["theta"])
    a.semilogy(th, r["intensity_phi0"][0], label=r"$\phi = 0$")
    a.semilogy(th, r["intensity_phi0"][1], label=r"$\phi = \pi/2$")
    a.set(xlabel=r"$\theta$ (deg)", ylabel=r"$|E|^2$ on the surface", title="ScriptTutorial: spheroid h = 10, E along the axis")
    a.legend()
    a = ax[1]
    keys = list(MATLAB)
    err = [max(abs(ours[k]/MATLAB[k] - 1), 1e-17) for k in keys]
    a.bar(range(len(keys)), err, color="C2")
    a.set_yscale("log")
    a.set_ylim(1e-17, 1e-10)
    a.set_xticks(range(len(keys)))
    a.set_xticklabels(keys)
    a.set(ylabel="|Python/MATLAB - 1|", title="ScriptTutorial cross-sections vs MATLAB")
    a = ax[2]
    a.plot(lam, sph["Qext"], "C0", label="spheroid, E along the axis")
    a.plot(lam, sph["Qext_oa"], "C0--", label="spheroid, OA")
    a.plot(lam, rod["Qext"], "C3", label="nanorod, E along the axis")
    a.plot(lam, rod["Qext_oa"], "C3--", label="nanorod, OA")
    a.set(xlabel="Wavelength (nm)", ylabel=r"$Q_{ext}$", title="Au 30 x 90 nm in water")
    a.legend()
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    return fig, r, ours, lam, sph, rod


if __name__ == "__main__":
    main(*sys.argv[1:2])
