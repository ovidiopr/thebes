#pragma once

#include "thebes/types.hpp"

namespace thebes {

// Dielectric function of gold, lambda in nm (Etchegoin et al. 2006 and erratum 2007; exp(-i omega t))
cdouble eps_au(double lambda_nm);

// Dielectric function of silver, lambda in nm (Drude model of Le Ru & Etchegoin 2009)
cdouble eps_ag(double lambda_nm);

// Dielectric function of silicon, lambda in nm, linear interpolation of Aspnes & Studna (1983), 206.6-826.6 nm; NaN outside
cdouble eps_si(double lambda_nm);

// Refractive indices n = sqrt(eps) with Im(n) >= 0, lambda in nm
cdouble n_au(double lambda_nm);
cdouble n_ag(double lambda_nm);
cdouble n_si(double lambda_nm);

}  // namespace thebes
