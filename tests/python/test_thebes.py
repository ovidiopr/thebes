import csv

import numpy as np
import pytest

import thebes as tb

# Axis along the lab x axis, wave along z, E along x: the SMARTIES incidence KxEz
KXEZ = tb.Incidence(beta=np.pi/2, alpha=0.0, psi=0.0)

ORDER = [("F1", "Cext"), ("F1", "Csca"), ("F1", "Cabs"), ("F1", "Cextoa"), ("F1", "Cscaoa"), ("F1", "Cabsoa"),
         ("F2", "Cext"), ("F2", "Csca"), ("F2", "Cabs"), ("F2", "Cextoa"), ("F2", "Cscaoa"), ("F2", "Cabsoa"),
         ("F2", "E2"), ("F2", "E2perp"), ("F2", "E4"),
         ("T1", "Cextoa"), ("T1", "Cscaoa"), ("T1", "Cabsoa"),
         ("T2", "Cextoa"), ("T2", "Cscaoa"), ("T2", "Cabsoa"), ("T2", "Cext"), ("T2", "Csca"), ("T2", "Cabs")]


def read(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


@pytest.fixture(scope="module")
def printed(ref):
    rows = read(ref/"smarties_printed.csv")
    return {k: float(r["matlab"]) for k, r in zip(ORDER, rows)}


@pytest.fixture(scope="module")
def cases(ref):
    return {r["case"]: r for r in read(ref/"smarties_cases.csv")}


def params(c):
    # smarties_cases.csv keeps the parameter names of the SMARTIES scripts
    return (tb.Spheroid(2*float(c["a"]), 2*float(c["c"])), float(c["k1"]), complex(float(c["s_re"]), float(c["s_im"])), int(c["N"]),
            int(c["nNbTheta"]))


def test_fixed_f1(printed, cases):
    shape = params(cases["F1"])[0]
    r = tb.fixed(*params(cases["F1"]), KXEZ)
    for q in ("Cext", "Csca", "Cabs"):
        assert r["fixed"][q] == pytest.approx(printed[("F1", q)], rel=1e-12)
        assert r["oa"][q] == pytest.approx(printed[("F1", q + "oa")], rel=1e-12)
    assert r["fixed"]["Qext"] == pytest.approx(r["fixed"]["Cext"]/(np.pi*shape.r_v**2), rel=1e-14)
    assert r["fixed"]["Albedo"] == pytest.approx(r["fixed"]["Csca"]/r["fixed"]["Cext"], rel=1e-14)
    f = r["coefficients"]
    k = r["tmatrix"].k
    assert (np.sum(np.abs(f.anm)**2) + np.sum(np.abs(f.bnm)**2))/k**2 == pytest.approx(r["fixed"]["Csca"], rel=1e-12)


def test_t1_orientation_average(printed, cases):
    t = tb.tmatrix(*params(cases["T1"]))
    for q in ("Cext", "Csca", "Cabs"):
        assert t.oa[q] == pytest.approx(printed[("T1", q + "oa")], rel=1e-12)


def test_surface_field_f2(printed, cases):
    c = cases["F2"]
    r = tb.surface_field(*params(c), KXEZ, 360)
    for q in ("E2", "E2perp", "E4"):
        assert r[q] == pytest.approx(printed[("F2", q)], rel=1e-11)
    assert r["Er"].shape == (2*int(c["N"]) + 1, 720)


def test_tutorial_t2_estimated_delta(printed, cases):
    c = cases["T2"]
    r = tb.fixed(*params(c), KXEZ, tb.Options(delta=-1))
    assert r["fixed"]["Cext"] == pytest.approx(printed[("T2", "Cext")], rel=1e-12)
    assert r["oa"]["Cext"] == pytest.approx(printed[("T2", "Cextoa")], rel=1e-12)


def test_sphere_t_matrix_equals_mie(ref):
    rows = [r for r in read(ref/"mie_coefficients.csv") if r["case"] == "S2_x5_m1.5"]
    t = tb.tmatrix(tb.Spheroid(10.0, 10.0), 1.0, 1.5 + 0.02j, 25, 50)
    T, n, m, p = tb.tmatrix_nmp(t)
    d = np.diag(T)
    for r in rows:
        nn = int(r["n"])
        if nn > 20:
            continue
        an = complex(float(r["an_re"]), float(r["an_im"]))
        bn = complex(float(r["bn_re"]), float(r["bn_im"]))
        assert abs(d[(n == nn) & (m == 0) & (p == 1)][0] + an) < 1e-12
        assert abs(d[(n == nn) & (m == 0) & (p == 0)][0] + bn) < 1e-12
    assert np.abs(T - np.diag(d)).max() < 1e-12


@pytest.mark.parametrize("shape,opts,tol", [(tb.Spheroid(2.0, 6.0), tb.Options(delta=8), 1e-12),
                                            (tb.Nanorod.from_rev(1.0, 2.0, 0.5), tb.Options(delta=12, algorithm=tb.Algorithm.Generic), 1e-5)])
def test_reciprocity(shape, opts, tol):
    t = tb.tmatrix(shape, 1.0, 1.5 + 0.02j, 12, 80, opts)
    T, n, m, p = tb.tmatrix_nmp(t)
    pos = {k: i for i, k in enumerate(zip(n, m, p))}
    j = np.array([pos[(a, -b, c)] for a, b, c in zip(n, m, p)])
    sign = (-1.0) ** np.add.outer(m, m)
    assert np.abs(T - sign*T[np.ix_(j, j)].T).max() < tol*np.abs(T).max()


def test_scattering_matrix_sphere(ref):
    mie = [r for r in read(ref/"mie_scattering_matrix.csv") if r["case"] == "S2_x5_m1.5"]
    t = tb.tmatrix(tb.Spheroid(10.0, 10.0), 1.0, 1.5 + 0.02j, 25, 50)
    sm = tb.scattering_matrix(t, 181)
    F11 = np.array([float(r["F11"]) for r in mie])
    F34 = np.array([float(r["F34"]) for r in mie])
    assert np.abs(sm["F11"] - F11).max() < 1e-12*F11.max()
    assert np.abs(sm["F34"] - F34).max() < 1e-12*F11.max()
    assert sm["g"] == pytest.approx(float(mie[0]["g"]), abs=1e-12)


def test_spectrum_matches_single_wavelength():
    lam = np.array([500.0, 650.0, 800.0])
    n = tb.n_au(lam)
    shape = tb.Spheroid(30.0, 90.0)
    inc = KXEZ
    spec = tb.spectrum(shape, lam, n, 1.33, 15, 40, inc)
    k, m = tb.k_and_m(lam, n, 1.33)
    for i in range(3):
        r = tb.fixed(shape, k[i], m[i], 15, 40, inc, tb.Options(nb=spec["nb"]))
        assert spec["Cext"][i] == pytest.approx(r["fixed"]["Cext"], rel=1e-14)
        assert spec["Qext_oa"][i] == pytest.approx(r["oa"]["Qext"], rel=1e-14)
    sf = tb.spectrum(shape, lam, n, 1.33, 15, 40, inc, 100)
    assert np.all(sf["E2"] > 1)


def test_spectrum_with_automatic_nmax_uses_all_azimuthal_orders():
    lam = np.array([650.0])
    shape = tb.Spheroid(30.0, 90.0)
    auto = tb.spectrum(shape, lam, tb.n_au(lam), 1.33, 0, 0, KXEZ)
    k, m = tb.k_and_m(lam, tb.n_au(lam), 1.33)
    r = tb.fixed(shape, k[0], m[0], auto["nmax"], auto["nquad"], KXEZ)
    assert auto["Cext"][0] == pytest.approx(r["fixed"]["Cext"], rel=1e-10)


def test_log_callback_reports_precision_loss():
    msgs = []
    opts = tb.Options(delta=32, algorithm=tb.Algorithm.Generic, log=msgs.append)
    tb.tmatrix(tb.Nanorod.from_rev(1.0, 2.0, 0.0), 1.0, 1.5 + 0.02j, 32, 148, opts)
    assert any("negative absorption" in m for m in msgs)


def test_materials_and_shapes():
    assert np.isnan(tb.eps_si(100.0))
    assert tb.n_au(650.0)/1.33 == pytest.approx(0.119065 + 2.67664j, abs=5e-6)
    assert tb.n_au(650.0) == pytest.approx(np.sqrt(tb.eps_au(650.0)), rel=1e-15)
    rod = tb.Nanorod(30.0, 90.0, 15.0)
    assert rod.r(0.0) == pytest.approx(45.0)
    assert rod.r(np.pi/2) == pytest.approx(15.0)
    assert rod.volume == pytest.approx(np.pi*15**2*60 + 4/3*np.pi*15**3)


def test_near_field_sphere_matches_mie(ref):
    rows = [r for r in read(ref/"mie_near_field.csv") if r["case"].startswith("D_")]
    r, k, m = float(rows[0]["r"]), float(rows[0]["k"]), complex(float(rows[0]["m_re"]), float(rows[0]["m_im"]))
    t = tb.tmatrix(tb.Spheroid(2*r, 2*r), k, m, 25, 60, tb.Options(get_r=True))
    x, y, z = (np.array([float(row[c]) for row in rows]) for c in "xyz")
    nf = t.near_field(tb.Incidence(), x, y, z)
    E = np.array([[complex(float(row[f"E{c}_re"]), float(row[f"E{c}_im"])) for c in "xyz"] for row in rows])
    H = np.array([[complex(float(row[f"H{c}_re"]), float(row[f"H{c}_im"])) for c in "xyz"] for row in rows])
    scale = np.abs(E).max()
    assert np.abs(nf["E"] - E).max()/scale < 1e-4
    assert np.abs(nf["H"] - H).max()/scale < 1e-4
    assert list(nf["inside"]) == list(np.sqrt(x**2 + y**2 + z**2) <= r)



def test_estimate_nmax_nquad_options():
    k, m = tb.k_and_m(650.0, tb.n_au(650.0), 1.33)
    rod = tb.Nanorod(20, 80, 10)
    nmax, nquad, err = tb.estimate_nmax_nquad(rod, k, m, full=True)
    assert nmax > 0 and nquad > 0 and 0 <= err < 0.05
    assert tb.estimate_nmax_nquad(rod, k, m, nmax=12)[0] == 12
    lam = np.linspace(500.0, 900.0, 9)
    n2, q2, e2, note = tb.estimate_nmax_nquad_range(rod, lam, tb.n_au(lam), 1.33)
    assert n2 > 0 and q2 > 0 and e2 >= 0
    spec = tb.spectrum(rod, lam, tb.n_au(lam), 1.33)
    assert spec["nmax"] == n2 and spec["nquad"] == q2 and spec["auto_error"] == pytest.approx(e2)


def test_estimate_error():
    k, m = tb.k_and_m(650.0, tb.n_au(650.0), 1.33)
    sph = tb.Spheroid(20, 60)
    nmax, nquad, err = tb.estimate_nmax_nquad(sph, k, m, full=True)
    quick, wisc = tb.estimate_error(sph, k, m, nmax, nquad)
    assert quick <= 1e-7 and wisc >= 1 and nmax >= wisc
    low, _ = tb.estimate_error(sph, k, m, 3, 16)
    assert low > 1e-4
    lam = np.linspace(500.0, 900.0, 9)
    e_range, w_range = tb.estimate_error_range(sph, lam, tb.n_au(lam), 1.33, nmax, nquad)
    assert e_range >= 0 and w_range >= 1
    with pytest.raises(ValueError):
        tb.estimate_error(sph, k, m, 0, 16)
