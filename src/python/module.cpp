#include <pybind11/eigen.h>
#include <pybind11/functional.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <memory>
#include <string>
#include <vector>

#include "thebes/materials.hpp"
#include "thebes/parallel.hpp"
#include "thebes/scattering_matrix.hpp"
#include "thebes/solve.hpp"
#include "thebes/version.hpp"

namespace py = pybind11;
using namespace thebes;

namespace {

// Python-side options; converted to thebes::Options with a GIL-safe log callback
struct PyOptions {
  bool get_r = false;
  int delta = 0;
  int nb = 0;
  std::vector<int> mvalues;
  bool symmetric_t = false;
  Algorithm algorithm = Algorithm::Auto;
  py::object log = py::none();
};

// T-matrix with the parameters it was computed for
struct PyTMatrix {
  ShapePtr shape;
  double k = 0.0;
  cdouble m;
  int nmax = 0;
  int nquad = 0;
  SolveTResult r;
};

Options to_options(const PyOptions* po) {
  Options o;
  if (!po) return o;
  o.get_r = po->get_r;
  o.delta = po->delta;
  o.nb = po->nb;
  o.mvalues = po->mvalues;
  o.symmetric_t = po->symmetric_t;
  o.algorithm = po->algorithm;
  if (!po->log.is_none()) {
    auto fn = std::make_shared<py::object>(po->log);
    o.log = [fn](const std::string& msg) {
      py::gil_scoped_acquire gil;
      (*fn)(msg);
    };
  }
  return o;
}

// Runs f with the GIL released
template <class F>
auto without_gil(F&& f) {
  py::gil_scoped_release release;
  return f();
}

py::dict q_dict(const CrossSections& c) {
  py::dict d;
  d["Qext"] = c.Qext;
  d["Qsca"] = c.Qsca;
  d["Qabs"] = c.Qabs;
  d["Albedo"] = c.Albedo;
  d["Cext"] = c.Cext;
  d["Csca"] = c.Csca;
  d["Cabs"] = c.Cabs;
  return d;
}

void put_field(py::dict& d, const SurfaceField& f) {
  d["E2"] = f.E2;
  d["E2perp"] = f.E2perp;
  d["E2par"] = f.E2par;
  d["Eabs"] = f.Eabs;
  d["E4"] = f.E4;
}

const TRm& block_for(const TRList& tr, int m) {
  for (const auto& b : tr)
    if (b.m == m) return b;
  throw py::index_error("azimuthal order m = " + std::to_string(m) + " not available");
}

py::array_t<double> vec(const std::vector<double>& v) { return py::array_t<double>(v.size(), v.data()); }

// Any scalar or 1-D array as a vector
std::vector<cdouble> as_cvec(const py::array_t<std::complex<double>, py::array::c_style | py::array::forcecast>& a) {
  return std::vector<cdouble>(a.data(), a.data() + a.size());
}

std::vector<double> as_dvec(const py::array_t<double, py::array::c_style | py::array::forcecast>& a) {
  return std::vector<double>(a.data(), a.data() + a.size());
}

py::dict spectrum_dict(const SpectrumResult& r) {
  const std::size_t L = r.lambda.size();
  auto col = [&](auto get, const auto& src) {
    std::vector<double> v(L);
    for (std::size_t i = 0; i < L; ++i) v[i] = get(src[i]);
    return vec(v);
  };
  auto qcols = [&](py::dict& d, const std::vector<CrossSections>& src, const std::string& suffix) {
    d[("Qext" + suffix).c_str()] = col([](const CrossSections& c) { return c.Qext; }, src);
    d[("Qsca" + suffix).c_str()] = col([](const CrossSections& c) { return c.Qsca; }, src);
    d[("Qabs" + suffix).c_str()] = col([](const CrossSections& c) { return c.Qabs; }, src);
    d[("Albedo" + suffix).c_str()] = col([](const CrossSections& c) { return c.Albedo; }, src);
    d[("Cext" + suffix).c_str()] = col([](const CrossSections& c) { return c.Cext; }, src);
    d[("Csca" + suffix).c_str()] = col([](const CrossSections& c) { return c.Csca; }, src);
    d[("Cabs" + suffix).c_str()] = col([](const CrossSections& c) { return c.Cabs; }, src);
  };
  py::dict d;
  d["lambda"] = vec(r.lambda);
  qcols(d, r.oa, "_oa");
  if (!r.fixed.empty()) qcols(d, r.fixed, "");
  if (!r.oriented.empty()) {
    std::vector<CrossSections> c;
    for (const auto& o : r.oriented) c.push_back(o.c);
    qcols(d, c, "");
  }
  if (!r.fields.empty()) {
    d["E2"] = col([](const SurfaceField& f) { return f.E2; }, r.fields);
    d["E2perp"] = col([](const SurfaceField& f) { return f.E2perp; }, r.fields);
    d["E2par"] = col([](const SurfaceField& f) { return f.E2par; }, r.fields);
    d["Eabs"] = col([](const SurfaceField& f) { return f.Eabs; }, r.fields);
    d["E4"] = col([](const SurfaceField& f) { return f.E4; }, r.fields);
  }
  d["delta"] = r.delta;
  d["nq"] = r.nq;
  d["nb"] = r.nb;
  d["nmax"] = r.nmax;
  d["nquad"] = r.nquad;
  d["auto_error"] = r.auto_error;
  return d;
}

PyTMatrix make_tmatrix(const ShapePtr& shape, double k, cdouble m, int nmax, int nquad, const Options& o) {
  PyTMatrix t{shape, k, m, nmax, nquad, {}};
  Params p{shape, k, m, nmax, nquad};
  t.r = without_gil([&] { return solve_t(p, o); });
  return t;
}

py::dict fixed_dict(const PyTMatrix& t, const Incidence& inc) {
  const FieldCoefficients f = field_coefficients(t.nmax, t.r.tr, make_incident(inc, t.nmax));
  py::dict d;
  d["fixed"] = q_dict(fixed_cross_sections(t.k, f, t.shape->r_volume_equivalent()));
  d["oa"] = q_dict(t.r.oa);
  d["coefficients"] = f;
  return d;
}

py::dict oriented_dict(const PyTMatrix& t, const Orientation& o, const Stokes& st) {
  const OrientedCrossSections r = without_gil([&] { return oriented_cross_sections(t.k, t.nmax, t.r.tr, o, st, t.shape->r_volume_equivalent()); });
  py::dict d = q_dict(r.c);
  d["Kext"] = std::vector<double>(r.Kext.begin(), r.Kext.end());
  d["Ksca"] = std::vector<double>(r.Ksca.begin(), r.Ksca.end());
  d["Kabs"] = std::vector<double>(r.Kabs.begin(), r.Kabs.end());
  return d;
}

py::dict field_dict(const PyTMatrix& t, const Incidence& inc, int nquad_field) {
  if (t.r.tr.empty() || !t.r.tr.front().has_r) throw py::value_error("R was not computed (Options(get_r=True))");
  py::dict d = fixed_dict(t, inc);
  const FieldCoefficients f = d["coefficients"].cast<FieldCoefficients>();
  const SurfaceField sf = without_gil([&] { return surface_field(f, t.k, t.m, t.shape, nquad_field); });
  d["area"] = sf.area;
  put_field(d, sf);
  d["theta"] = sf.theta;
  d["r"] = sf.r;
  d["Er"] = sf.E.Er;
  d["Etheta"] = sf.E.Et;
  d["Ephi"] = sf.E.Ef;
  d["intensity_phi0"] = theta_dep_intensity(sf.E, {0.0, pi/2});
  return d;
}

py::dict near_field_dict(const PyTMatrix& t, const Incidence& inc, const VectorXd& x, const VectorXd& y, const VectorXd& z) {
  if (t.r.tr.empty() || !t.r.tr.front().has_r) throw py::value_error("R was not computed (Options(get_r=True))");
  if (x.size() != y.size() || x.size() != z.size()) throw py::value_error("x, y and z must have equal length");
  const FieldCoefficients f = field_coefficients(t.nmax, t.r.tr, make_incident(inc, t.nmax));
  const NearField nf = without_gil([&] { return near_field(f, inc, t.k, t.m, t.shape, x, y, z); });
  py::dict d;
  d["E"] = MatrixXcd(nf.E.transpose());
  d["H"] = MatrixXcd(nf.H.transpose());
  d["inside"] = nf.inside;
  return d;
}

}  // namespace

PYBIND11_MODULE(_core, mod) {
  mod.doc() = "T-matrix (EBCM) light scattering by axisymmetric, mirror-symmetric particles: spheroids, nanorods and Chebyshev particles";
  mod.def("version", &version);
  mod.def("set_num_threads", &set_num_threads, py::arg("n"),
          "Number of threads for spectra, scattering matrices and near fields, from any thread (<= 0: all processors); no effect without "
          "OpenMP");

  py::enum_<Algorithm>(mod, "Algorithm").value("Auto", Algorithm::Auto).value("Spheroid", Algorithm::Spheroid).value("Generic", Algorithm::Generic);

  py::class_<Shape, std::shared_ptr<Shape>>(mod, "Shape")
      .def("r", py::vectorize(&Shape::r), py::arg("theta"))
      .def("drdt", py::vectorize(&Shape::drdt), py::arg("theta"))
      .def_property_readonly("volume", &Shape::volume)
      .def_property_readonly("surface_area", &Shape::surface_area)
      .def_property_readonly("r_max", &Shape::r_max)
      .def_property_readonly("r_min", &Shape::r_min)
      .def_property_readonly("r_v", &Shape::r_volume_equivalent)
      .def_property_readonly("breakpoints", &Shape::breakpoints)
      .def_property_readonly("is_spheroid", &Shape::is_spheroid)
      .def("__repr__", &Shape::name);
  py::class_<Spheroid, Shape, std::shared_ptr<Spheroid>>(mod, "Spheroid")
      .def(py::init<double, double>(), py::arg("diameter"), py::arg("length"),
           "Spheroid of transverse diameter and length along its symmetry axis (length > diameter: prolate)")
      .def_static("from_rev", &Spheroid::from_rev, py::arg("r_v"), py::arg("aspect"),
                  "Spheroid from the volume-equivalent radius and the aspect ratio length/diameter (> 1 prolate, < 1 oblate)")
      .def_property_readonly("diameter", &Spheroid::diameter)
      .def_property_readonly("length", &Spheroid::length)
      .def_property_readonly("aspect", &Spheroid::aspect);
  py::class_<Nanorod, Shape, std::shared_ptr<Nanorod>>(mod, "Nanorod")
      .def(py::init<double, double, double>(), py::arg("diameter"), py::arg("length"), py::arg("cap_height"),
           "Cylinder of the given diameter with half-spheroid caps of height cap_height (0: flat, diameter/2: hemispheres) and total "
           "length")
      .def_static("from_rev", &Nanorod::from_rev, py::arg("r_v"), py::arg("aspect"), py::arg("cap_aspect"),
                  "Nanorod from the volume-equivalent radius, the aspect ratio length/diameter and the cap aspect ratio "
                  "cap_height/radius")
      .def_property_readonly("diameter", &Nanorod::diameter)
      .def_property_readonly("length", &Nanorod::length)
      .def_property_readonly("cap_height", &Nanorod::cap_height)
      .def_property_readonly("aspect", &Nanorod::aspect)
      .def_property_readonly("cap_aspect", &Nanorod::cap_aspect)
      .def_property_readonly("corner_angle", &Nanorod::corner_angle);

  py::class_<Chebyshev, Shape, std::shared_ptr<Chebyshev>>(mod, "Chebyshev")
      .def(py::init<double, double, int>(), py::arg("r0"), py::arg("eps"), py::arg("n"), "r = r0 (1 + eps cos(n theta)), |eps| < 1, even n >= 2")
      .def_static("from_rev", &Chebyshev::from_rev, py::arg("r_v"), py::arg("eps"), py::arg("n"))
      .def_property_readonly("r0", &Chebyshev::r0)
      .def_property_readonly("eps", &Chebyshev::eps)
      .def_property_readonly("n", &Chebyshev::degree);

  py::class_<Orientation>(mod, "Orientation")
      .def(py::init([](double beta, double alpha, double spread, int n_gamma, int n_psi) {
             Orientation o;
             o.beta = beta;
             o.alpha = alpha;
             o.spread = spread;
             o.n_gamma = n_gamma;
             o.n_psi = n_psi;
             return o;
           }),
           py::arg("beta") = 0.0, py::arg("alpha") = 0.0, py::arg("spread") = 0.0, py::arg("n_gamma") = 16, py::arg("n_psi") = 24,
           "Particle axis at angle beta to the beam (lab z) and azimuth alpha from lab x, with angular spread (radians)")
      .def_readwrite("beta", &Orientation::beta)
      .def_readwrite("alpha", &Orientation::alpha)
      .def_readwrite("spread", &Orientation::spread)
      .def_readwrite("n_gamma", &Orientation::n_gamma)
      .def_readwrite("n_psi", &Orientation::n_psi);
  py::class_<Stokes>(mod, "Stokes")
      .def(py::init([](double i, double q, double u, double v) { return Stokes{i, q, u, v}; }), py::arg("I") = 1.0, py::arg("Q") = 0.0,
           py::arg("U") = 0.0, py::arg("V") = 0.0, "Stokes vector of the beam in the lab frame; Q > 0 along x, V = -2 Im(Ex Ey*)")
      .def_readwrite("I", &Stokes::I)
      .def_readwrite("Q", &Stokes::Q)
      .def_readwrite("U", &Stokes::U)
      .def_readwrite("V", &Stokes::V);

  py::class_<PyOptions>(mod, "Options")
      .def(py::init([](bool get_r, int delta, int nb, std::vector<int> mvalues, bool symmetric_t, Algorithm algorithm, py::object log) {
             return PyOptions{get_r, delta, nb, std::move(mvalues), symmetric_t, algorithm, std::move(log)};
           }),
           py::arg("get_r") = false, py::arg("delta") = 0, py::arg("nb") = 0, py::arg("mvalues") = std::vector<int>{},
           py::arg("symmetric_t") = false, py::arg("algorithm") = Algorithm::Auto, py::arg("log") = py::none())
      .def_readwrite("get_r", &PyOptions::get_r)
      .def_readwrite("delta", &PyOptions::delta)
      .def_readwrite("nb", &PyOptions::nb)
      .def_readwrite("mvalues", &PyOptions::mvalues)
      .def_readwrite("symmetric_t", &PyOptions::symmetric_t)
      .def_readwrite("algorithm", &PyOptions::algorithm)
      .def_readwrite("log", &PyOptions::log);

  py::class_<Incidence>(mod, "Incidence")
      .def(py::init([](double beta, double alpha, double psi) { return Incidence{beta, alpha, psi}; }), py::arg("beta") = 0.0,
           py::arg("alpha") = 0.0, py::arg("psi") = 0.0,
           "Plane wave along the lab +z axis with E = cos(psi) x + sin(psi) y, on a particle whose axis is at angle beta from the "
           "beam and azimuth alpha from x (radians); the default is a wave along the axis with E along x")
      .def_readwrite("beta", &Incidence::beta)
      .def_readwrite("alpha", &Incidence::alpha)
      .def_readwrite("psi", &Incidence::psi)
      .def("__repr__", [](const Incidence& i) {
        return "Incidence(beta=" + std::to_string(i.beta) + ", alpha=" + std::to_string(i.alpha) + ", psi=" + std::to_string(i.psi) + ")";
      });

  py::class_<FieldCoefficients>(mod, "FieldCoefficients")
      .def_readonly("nmax", &FieldCoefficients::nmax)
      .def_readonly("ainc", &FieldCoefficients::ainc)
      .def_readonly("binc", &FieldCoefficients::binc)
      .def_readonly("anm", &FieldCoefficients::anm)
      .def_readonly("bnm", &FieldCoefficients::bnm)
      .def_readonly("cnm", &FieldCoefficients::cnm)
      .def_readonly("dnm", &FieldCoefficients::dnm)
      .def_readonly("has_internal", &FieldCoefficients::has_internal);

  py::class_<PyTMatrix>(mod, "TMatrix")
      .def_property_readonly("oa", [](const PyTMatrix& t) { return q_dict(t.r.oa); })
      .def_readonly("k", &PyTMatrix::k)
      .def_readonly("m", &PyTMatrix::m)
      .def_readonly("nmax", &PyTMatrix::nmax)
      .def_readonly("nquad", &PyTMatrix::nquad)
      .def_readonly("shape", &PyTMatrix::shape)
      .def_property_readonly("delta", [](const PyTMatrix& t) { return t.r.delta; })
      .def_property_readonly("nq", [](const PyTMatrix& t) { return t.r.nq; })
      .def_property_readonly("nb", [](const PyTMatrix& t) { return t.r.nb; })
      .def_property_readonly("mvalues", [](const PyTMatrix& t) {
        std::vector<int> v;
        for (const auto& b : t.r.tr) v.push_back(b.m);
        return v;
      })
      .def_property_readonly("has_r", [](const PyTMatrix& t) { return !t.r.tr.empty() && t.r.tr.front().has_r; })
      .def(
          "matrix",
          [](const PyTMatrix& t, int m, const std::string& kind) {
            const auto& b = block_for(t.r.tr, m);
            if (kind == "R" && !b.has_r) throw py::value_error("R was not computed (Options(get_r=True))");
            VectorXi n;
            MatrixXcd M = full_matrix(kind == "R" ? b.R : b.T, &n);
            return py::make_tuple(M, n);
          },
          py::arg("m"), py::arg("kind") = "T",
          "Full matrix [[M11, M12], [M21, M22]] for the azimuthal order m (1: magnetic, 2: electric) and the n values of each block")
      .def("fixed", &fixed_dict, py::arg("incidence") = Incidence{},
           "Efficiencies, cross-sections and coefficients (particle frame) for a fixed orientation")
      .def("oriented", &oriented_dict, py::arg("orientation"), py::arg("stokes") = Stokes{},
           "Aligned or partially aligned particle in a beam of any polarization: efficiencies, cross-sections and their polarization "
           "dependence C = K0 + K1 Q/I + K2 U/I + K3 V/I (Kext, Ksca, Kabs); needs every m up to nmax")
      .def("surface_field", &field_dict, py::arg("incidence") = Incidence{}, py::arg("nquad_field") = 360,
           "Fixed orientation plus the surface field (by azimuthal order, [2 nmax + 1 x T]) and its averages; needs get_r")
      .def("near_field", &near_field_dict, py::arg("incidence"), py::arg("x"), py::arg("y"), py::arg("z"),
           "E and H (units of E0/Z, Z the host impedance), [n x 3] each in lab components, at points (x, y, z) of the lab frame, and "
           "whether each is inside; needs get_r");

  mod.def(
      "tmatrix",
      [](const ShapePtr& shape, double k, cdouble m, int nmax, int nquad, const PyOptions* opts) {
        return make_tmatrix(shape, k, m, nmax, nquad, to_options(opts));
      },
      py::arg("shape"), py::arg("k"), py::arg("m"), py::arg("nmax"), py::arg("nquad"), py::arg("options") = nullptr,
      "T-matrix and orientation-averaged efficiencies for host wavenumber k and relative refractive index m");

  mod.def(
      "estimate_nmax_nquad",
      [](const ShapePtr& shape, double k, cdouble m, double accuracy, const PyOptions* opts, int nmax, int nquad, bool full) -> py::object {
        Params p{shape, k, m, std::max(0, nmax), std::max(0, nquad)};
        const Options o = to_options(opts);
        int N = 0, NQ = 0;
        double err = 0;
        const bool ok = without_gil([&] { return estimate_nmax_nquad(p, o, accuracy, N, NQ, &err); });
        if (!ok) throw py::value_error("no nmax converges Cext for this particle at this wavelength (beyond double precision)");
        if (full) return py::make_tuple(N, NQ, err);
        return py::make_tuple(N, NQ);
      },
      py::arg("shape"), py::arg("k"), py::arg("m"), py::arg("accuracy") = 1e-8, py::arg("options") = nullptr, py::arg("nmax") = 0,
      py::arg("nquad") = 0, py::arg("full") = false,
      "nmax and nquad that converge the orientation-averaged Cext to the relative accuracy, or the best that double precision allows "
      "(nmax at least the Wiscombe value for k r_max); nmax or nquad > 0 are kept; full=True also returns the estimated relative error");

  mod.def(
      "estimate_nmax_nquad_range",
      [](const ShapePtr& shape, py::array_t<double, py::array::c_style | py::array::forcecast> lambda,
         py::array_t<std::complex<double>, py::array::c_style | py::array::forcecast> n, double n_host, double accuracy, const PyOptions* opts,
         int nmax, int nquad) {
        const auto sp = SpectrumParams::from_index(shape, as_dvec(lambda), as_cvec(n), n_host, std::max(0, nmax), std::max(0, nquad));
        const Options o = to_options(opts);
        int N = 0, NQ = 0;
        double err = 0;
        std::string note;
        const bool ok = without_gil([&] { return estimate_nmax_nquad_spectrum(sp, o, accuracy, N, NQ, &err, &note); });
        if (!ok) throw py::value_error("no nmax converges Cext for this particle: " + note);
        return py::make_tuple(N, NQ, err, note);
      },
      py::arg("shape"), py::arg("lambda_"), py::arg("n"), py::arg("n_host") = 1.0, py::arg("accuracy") = 1e-8, py::arg("options") = nullptr,
      py::arg("nmax") = 0, py::arg("nquad") = 0,
      "One (nmax, nquad) for a whole spectrum, with the worst estimated relative error of Cext and any warning: (nmax, nquad, err, note)");

  mod.def(
      "estimate_error",
      [](const ShapePtr& shape, double k, cdouble m, int nmax, int nquad, const PyOptions* opts) {
        Params p;
        p.shape = shape;
        p.k = k;
        p.m = m;
        p.nmax = nmax;
        p.nquad = nquad;
        const Options o = to_options(opts);
        int w = 0;
        const double err = without_gil([&] { return estimate_error(p, o, &w); });
        return py::make_tuple(err, w);
      },
      py::arg("shape"), py::arg("k"), py::arg("m"), py::arg("nmax"), py::arg("nquad"), py::arg("options") = nullptr,
      "Quick estimate of the relative error of Cext for given nmax and nquad: the larger relative change to nmax + 4 and to "
      "1.5 nquad (azimuthal orders 0 and 1). It does not see the stable wrong values below the Wiscombe value: (err, wiscombe)");

  mod.def(
      "estimate_error_range",
      [](const ShapePtr& shape, py::array_t<double, py::array::c_style | py::array::forcecast> lambda,
         py::array_t<std::complex<double>, py::array::c_style | py::array::forcecast> n, double n_host, int nmax, int nquad,
         const PyOptions* opts) {
        const auto sp = SpectrumParams::from_index(shape, as_dvec(lambda), as_cvec(n), n_host, nmax, nquad);
        const Options o = to_options(opts);
        int w = 0;
        const double err = without_gil([&] { return estimate_error_spectrum(sp, o, &w); });
        return py::make_tuple(err, w);
      },
      py::arg("shape"), py::arg("lambda_"), py::arg("n"), py::arg("n_host"), py::arg("nmax"), py::arg("nquad"), py::arg("options") = nullptr,
      "estimate_error for a spectrum: the worst over the shortest, middle and longest wavelengths and the largest k|m|, with the "
      "largest Wiscombe value there: (err, wiscombe)");

  mod.def(
      "fixed",
      [](const ShapePtr& shape, double k, cdouble m, int nmax, int nquad, const Incidence& inc, const PyOptions* opts) {
        const PyTMatrix t = make_tmatrix(shape, k, m, nmax, nquad, to_options(opts));
        py::dict d = fixed_dict(t, inc);
        d["tmatrix"] = t;
        return d;
      },
      py::arg("shape"), py::arg("k"), py::arg("m"), py::arg("nmax"), py::arg("nquad"), py::arg("incidence") = Incidence{},
      py::arg("options") = nullptr, "Efficiencies, cross-sections and coefficients (particle frame) for a fixed orientation");

  mod.def(
      "surface_field",
      [](const ShapePtr& shape, double k, cdouble m, int nmax, int nquad, const Incidence& inc, int nquad_field, const PyOptions* opts) {
        Options o = to_options(opts);
        o.get_r = true;
        const PyTMatrix t = make_tmatrix(shape, k, m, nmax, nquad, o);
        return field_dict(t, inc, nquad_field);
      },
      py::arg("shape"), py::arg("k"), py::arg("m"), py::arg("nmax"), py::arg("nquad"), py::arg("incidence") = Incidence{}, py::arg("nquad_field") = 360,
      py::arg("options") = nullptr, "Fixed orientation plus the surface field and its averages");

  mod.def(
      "scattering_matrix",
      [](const PyTMatrix& t, int n_theta) {
        if (!t.r.oa.Csca) throw py::value_error("empty T-matrix");
        auto sm = without_gil([&] { return scattering_matrix_oa(t.r.tr, t.k, t.r.oa.Csca, n_theta); });
        py::dict d;
        d["theta"] = sm.theta_deg;
        d["F11"] = sm.F11;
        d["F22"] = sm.F22;
        d["F33"] = sm.F33;
        d["F44"] = sm.F44;
        d["F12"] = sm.F12;
        d["F34"] = sm.F34;
        d["alpha1"] = sm.alpha1;
        d["alpha2"] = sm.alpha2;
        d["alpha3"] = sm.alpha3;
        d["alpha4"] = sm.alpha4;
        d["beta1"] = sm.beta1;
        d["beta2"] = sm.beta2;
        d["g"] = sm.g;
        return d;
      },
      py::arg("tmatrix"), py::arg("n_theta") = 181, "Orientation-averaged scattering matrix at n_theta scattering angles (deg) from 0 to 180");

  mod.def(
      "spectrum",
      [](const ShapePtr& shape, py::array_t<double, py::array::c_style | py::array::forcecast> lambda,
         py::array_t<std::complex<double>, py::array::c_style | py::array::forcecast> n,
         double n_host, int nmax, int nquad, const Incidence* inc, int nquad_field, const PyOptions* opts) {
        const auto sp = SpectrumParams::from_index(shape, as_dvec(lambda), as_cvec(n), n_host, nmax, nquad);
        const Options o = to_options(opts);
        if (nquad_field > 0 && !inc) throw py::value_error("surface fields need an incidence");
        auto r = without_gil([&] {
          if (!inc) return solve_t_spectrum(sp, o);
          if (nquad_field > 0) return solve_surface_field_spectrum(sp, *inc, nquad_field, o);
          return solve_fixed_spectrum(sp, *inc, o);
        });
        return spectrum_dict(r);
      },
      py::arg("shape"), py::arg("lambda_"), py::arg("n"), py::arg("n_host") = 1.0, py::arg("nmax") = 0, py::arg("nquad") = 0,
      py::arg("incidence") = nullptr, py::arg("nquad_field") = 0, py::arg("options") = nullptr,
      "Spectra for the particle refractive index n and host index n_host; nmax, nquad <= 0 are chosen automatically; with an "
      "incidence, also the fixed orientation (and surface fields for nquad_field > 0)");

  mod.def(
      "oriented_spectrum",
      [](const ShapePtr& shape, py::array_t<double, py::array::c_style | py::array::forcecast> lambda,
         py::array_t<std::complex<double>, py::array::c_style | py::array::forcecast> n, double n_host, int nmax, int nquad,
         const Orientation& orientation, const Stokes& stokes, const PyOptions* opts) {
        const auto sp = SpectrumParams::from_index(shape, as_dvec(lambda), as_cvec(n), n_host, nmax, nquad);
        const Options o = to_options(opts);
        auto r = without_gil([&] { return solve_oriented_spectrum(sp, orientation, stokes, o); });
        return spectrum_dict(r);
      },
      py::arg("shape"), py::arg("lambda_"), py::arg("n"), py::arg("n_host") = 1.0, py::arg("nmax") = 0, py::arg("nquad") = 0,
      py::arg("orientation") = Orientation{}, py::arg("stokes") = Stokes{}, py::arg("options") = nullptr,
      "Aligned or partially aligned particles: efficiencies and cross-sections for the beam, plus the orientation averages (_oa)");

  mod.def("eps_au", py::vectorize(&eps_au), py::arg("lambda_nm"), "Gold dielectric function");
  mod.def("eps_ag", py::vectorize(&eps_ag), py::arg("lambda_nm"), "Silver dielectric function");
  mod.def("eps_si", py::vectorize(&eps_si), py::arg("lambda_nm"), "Silicon dielectric function, NaN outside 206.6-826.6 nm");
  mod.def("n_au", py::vectorize(&n_au), py::arg("lambda_nm"), "Gold refractive index");
  mod.def("n_ag", py::vectorize(&n_ag), py::arg("lambda_nm"), "Silver refractive index");
  mod.def("n_si", py::vectorize(&n_si), py::arg("lambda_nm"), "Silicon refractive index, NaN outside 206.6-826.6 nm");
}
