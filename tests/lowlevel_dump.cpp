// Prints psi_n and xi_n (C++ library) for the arguments in riccati_bessel.csv, for plotting
#include <cstdio>
#include <map>

#include "thebes/angular.hpp"
#include "thebes/special.hpp"
#include "test_utils.hpp"

int main() {
  const auto csv = testutil::read_csv(testutil::ref("lowlevel/riccati_bessel.csv"));
  std::map<std::pair<double, double>, int> args;
  for (const auto& r : csv.rows) args[{r[0], r[1]}] = static_cast<int>(r[2]);
  std::printf("z_re,z_im,n,psi_re,psi_im,xi_re,xi_im\n");
  for (const auto& [z, nmax] : args) {
    const auto rb = thebes::special::riccati_bessel<double>(thebes::cdouble(z.first, z.second), nmax);
    for (int n = 0; n <= nmax; ++n)
      std::printf("%.17g,%.17g,%d,%.17g,%.17g,%.17g,%.17g\n", z.first, z.second, n, rb.psi[n].real(), rb.psi[n].imag(),
                  rb.zeta[n].real(), rb.zeta[n].imag());
  }
  const auto ang = testutil::read_csv(testutil::ref("lowlevel/angular.csv"));
  std::vector<double> th;
  for (const auto& r : ang.rows)
    if (th.empty() || th.back() != r[0]) th.push_back(r[0]);
  thebes::ArrayXd t = Eigen::Map<thebes::ArrayXd>(th.data(), static_cast<Eigen::Index>(th.size()));
  const auto pt = thebes::pi_tau(25, t);
  std::fprintf(stderr, "theta,n,m,pi,tau\n");
  for (Eigen::Index i = 0; i < t.size(); ++i)
    for (int n = 1; n <= 25; ++n)
      for (int m = 0; m <= n; ++m)
        std::fprintf(stderr, "%.17g,%d,%d,%.17g,%.17g\n", t(i), n, m, pt.Pi(i, thebes::p_index(n, m)), pt.Tau(i, thebes::p_index(n, m)));
  return 0;
}
