import numpy as np
import pytest

import thebes as tb

# Axis along the lab x axis, wave along z, E along x: the SMARTIES incidence KxEz
KXEZ = tb.Incidence(beta=np.pi/2, alpha=0.0, psi=0.0)


def test_oriented_limits():
    k, m = tb.k_and_m(650.0, tb.n_au(650.0), 1.33)
    t = tb.tmatrix(tb.Chebyshev.from_rev(20, 0.1, 4), k, m, nmax=20, nquad=120)
    o = tb.Orientation(beta=1.0, alpha=0.3)
    cx = t.oriented(o, tb.Stokes(1, 1, 0, 0))["Cext"]
    cy = t.oriented(o, tb.Stokes(1, -1, 0, 0))["Cext"]
    un = t.oriented(o, tb.Stokes())
    assert un["Cext"] == pytest.approx(0.5*(cx + cy), rel=1e-12)
    assert abs(un["Kext"][3]) < 1e-12*un["Cext"]
    iso = t.oriented(tb.Orientation(spread=1e8), tb.Stokes(1, 0.3, 0.2, 0.1))
    assert iso["Cext"] == pytest.approx(t.oa["Cext"], rel=1e-9)
    assert iso["Qext"] == pytest.approx(t.oa["Qext"], rel=1e-9)


def test_aligned_equals_fixed_incidence():
    k, m = tb.k_and_m(650.0, tb.n_au(650.0), 1.33)
    t = tb.tmatrix(tb.Spheroid(30, 90), k, m, nmax=10, nquad=40)
    side = tb.Orientation(beta=np.pi/2)
    assert t.oriented(side, tb.Stokes(1, 1, 0, 0))["Cext"] == pytest.approx(t.fixed(KXEZ)["fixed"]["Cext"], rel=1e-12)


def test_oriented_spectrum():
    lam = np.array([600.0, 715.0])
    spec = tb.oriented_spectrum(tb.Spheroid(30, 90), lam, tb.n_au(lam), 1.33, orientation=tb.Orientation(beta=np.pi/2),
                                stokes=tb.Stokes(1, 1, 0, 0))
    assert np.all(spec["Cext"] > spec["Cext_oa"])
    assert np.allclose(spec["Cext"], spec["Csca"] + spec["Cabs"], rtol=1e-12)


def test_chebyshev_odd_rejected():
    with pytest.raises(Exception):
        tb.Chebyshev(1.0, 0.1, 3)


def test_incidence_lab_frame():
    t = tb.tmatrix(tb.Spheroid(30.0, 90.0), 2*np.pi*1.33/700, tb.n_au(700.0)/1.33, 12, 40, tb.Options(get_r=True))
    inc = tb.Incidence()
    assert (inc.beta, inc.alpha, inc.psi) == (0.0, 0.0, 0.0)
    # E along y on an axis at (beta, alpha) is the aligned particle with Q = -1
    o = tb.Orientation(beta=0.9, alpha=0.4)
    assert t.fixed(tb.Incidence(0.9, 0.4, np.pi/2))["fixed"]["Cext"] == pytest.approx(t.oriented(o, tb.Stokes(1, -1, 0, 0))["Cext"], rel=1e-12)
    # far from the particle along +z the field is mostly the incident wave, polarized along x for psi = 0
    nf = t.near_field(tb.Incidence(0.9, 0.4, 0.0), np.array([0.0]), np.array([0.0]), np.array([3000.0]))
    E = nf["E"][0]
    assert abs(E[0]) > 10*abs(E[1]) and abs(E[2]) < 1e-12 + 0.1*abs(E[0])
