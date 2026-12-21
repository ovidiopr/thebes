#pragma once

#include <vector>

#include "thebes/types.hpp"

namespace thebes {

// How the products zeta_n(x) psi_k(mx) are formed
enum class BesselProductMode {
  Spheroid,  // terms that integrate to zero for spheroids are removed (F+ products)
  Generic    // plain products, valid for any mirror-symmetric axisymmetric shape
};

// F+_{nk}(x), the part of x chi_n(x) psi_k(mx) without negative powers of x, for k = n-4, n-6, ... >= 0 (entry k)
std::vector<cdouble> fplus_row(int n, cdouble m, double x);

// F+/x for 0 <= n, k <= nmax, n + k even; [N+1 x N+1 x X]; also returns chi_n(x) [X x N+1] and psi_k(mx) [X x N+1]
Tensor3cd fplus_over_x(int nmax, cdouble m, const ArrayXd& x, ArrayXXd* chi = nullptr, ArrayXXcd* psi = nullptr);

// Bessel products and helpers for the P and Q integrals (Somerville et al., JQSRT 123, 153, 2013)
struct BesselProducts {
  // [X x N x N] with (x index, n - 1, k - 1); the x index runs fastest
  Tensor3cd zetapsi;                    // zeta_n psi_k (n + k even)
  Tensor3cd zetaprimepsi;               // zeta'_n psi_k (n + k odd)
  Tensor3cd zetapsiprime;               // zeta_n psi'_k (n + k odd)
  Tensor3cd zetaprimepsiprime_nn;  // zeta'_n psi'_k + n(n+1) zeta_n psi_k/(m x^2) (n + k even)
  Tensor3cd zetaprimepsiprime_kk;  // zeta'_n psi'_k + k(k+1) zeta_n psi_k/(m x^2) (n + k even)
  // [X x N] integrands of the diagonal terms, Eqs. 25-27
  MatrixXcd diag_L1, diag_L2, diag_L3;
};

// Products with zeta (for Q) and with psi (for P), n, k = 1..nmax, using nb >= nmax orders for the F+ products
void modified_bessel_products(int nmax, cdouble m, const ArrayXd& x, int nb, BesselProductMode mode, BesselProducts& zetapsi,
                              BesselProducts& psipsi);

}  // namespace thebes
