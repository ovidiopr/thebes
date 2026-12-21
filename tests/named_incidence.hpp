#pragma once

// Particle-frame incidences named as in SMARTIES ("KxEz": wavevector along x, electric field along z of the particle frame), used
// by the tests that compare with SMARTIES; the library itself describes the wave in the lab frame (thebes::Incidence)

#include <array>
#include <cmath>
#include <stdexcept>
#include <string>

#include "thebes/incident.hpp"

namespace thebes_test {

inline thebes::IncidentParams named_incident(const std::string& type, int nmax) {
  const bool ok = type.size() == 4 && type[0] == 'K' && type[2] == 'E' && std::string("xyz").find(type[1]) != std::string::npos &&
                  std::string("xyz").find(type[3]) != std::string::npos && type[1] != type[3];
  if (!ok) throw std::invalid_argument("named_incident: unknown incidence type '" + type + "'");
  auto axis = [](char a) -> std::array<double, 3> {
    if (a == 'x') return {1, 0, 0};
    if (a == 'y') return {0, 1, 0};
    return {0, 0, 1};
  };
  const auto k = axis(type[1]), e = axis(type[3]);
  const double th = std::acos(k[2]), ph = std::atan2(k[1], k[0]);
  const double ct = std::cos(th), st = std::sin(th), cp = std::cos(ph), sp = std::sin(ph);
  const double eth = e[0]*ct*cp + e[1]*ct*sp - e[2]*st, eph = -e[0]*sp + e[1]*cp;
  thebes::IncidentParams p = thebes::make_incident(th, ph, std::atan2(eph, eth), nmax);
  if (type[1] == 'z') p.mvalues = {1};
  return p;
}

}  // namespace thebes_test
