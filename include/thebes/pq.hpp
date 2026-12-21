#pragma once

#include <vector>

#include "thebes/bessel_products.hpp"
#include "thebes/geometry.hpp"
#include "thebes/mode_matrix.hpp"

namespace thebes {

// P and Q for the azimuthal orders in mvalues, host wavenumber k and relative index m: spheroid algorithm of Somerville et al. (2013), or plain products for any mirror-symmetric shape
PQList calculate_pq(int nmax, const std::vector<int>& mvalues, const Geometry& geom, double k, cdouble m, int nb,
                    BesselProductMode mode);

// Spheroid algorithm for spheroids, generic algorithm otherwise
BesselProductMode default_mode(const Geometry& geom);

}  // namespace thebes
