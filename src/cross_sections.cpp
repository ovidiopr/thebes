#include "thebes/cross_sections.hpp"

namespace thebes {

void set_efficiencies(CrossSections& c, double r_v) {
  const double area = pi*r_v*r_v;
  if (area > 0.0) {
    c.Qext = c.Cext/area;
    c.Qsca = c.Csca/area;
    c.Qabs = c.Cabs/area;
  }
  c.Albedo = c.Cext != 0.0 ? c.Csca/c.Cext : 0.0;
}

CrossSections average_cross_sections(double k, const TRList& tr, double r_v) {
  cdouble ext = 0.0;
  double sca = 0.0;
  for (const auto& e : tr) {
    const double f = (e.m == 0) ? 0.5 : 1.0;
    for (const Subsystem* t : {&e.T.even, &e.T.odd}) {
      ext += f*(t->MM().trace() + t->NN().trace());
      sca += f*t->A.squaredNorm();
    }
  }
  CrossSections c;
  c.Cext = -4.0*pi/(k*k)*ext.real();
  c.Csca = 4.0*pi/(k*k)*sca;
  c.Cabs = c.Cext - c.Csca;
  set_efficiencies(c, r_v);
  return c;
}

CrossSections fixed_cross_sections(double k, const FieldCoefficients& f, double r_v) {
  const double sca = f.anm.squaredNorm() + f.bnm.squaredNorm();
  const cdouble ext = f.anm.dot(f.ainc) + f.bnm.dot(f.binc);
  CrossSections c;
  c.Csca = sca/(k*k);
  c.Cext = -ext.real()/(k*k);
  c.Cabs = c.Cext - c.Csca;
  set_efficiencies(c, r_v);
  return c;
}

}  // namespace thebes
