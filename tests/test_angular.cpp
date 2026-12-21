#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <vector>

#include "thebes/angular.hpp"
#include "test_utils.hpp"

TEST_CASE("pi_nm, tau_nm, P_n match exact references", "[angular]") {
  const auto csv = testutil::read_csv(testutil::ref("lowlevel/angular.csv"));
  std::vector<double> thetas;
  for (const auto& r : csv.rows)
    if (thetas.empty() || thetas.back() != r[0]) thetas.push_back(r[0]);
  const int nmax = 25;
  thebes::ArrayXd th = Eigen::Map<thebes::ArrayXd>(thetas.data(), static_cast<Eigen::Index>(thetas.size()));
  const auto pt = thebes::pi_tau(nmax, th);
  double worst = 0.0;
  for (const auto& r : csv.rows) {
    int it = 0;
    while (thetas[it] != r[0]) ++it;
    const int n = static_cast<int>(r[1]), m = static_cast<int>(r[2]);
    // scale by sqrt(n(n+1)), the size of pi and tau
    const double scale = std::sqrt(n*(n + 1.0));
    const double sp = (m % 2 == 1) ? 1.0 : -1.0, st = (m % 2 == 0) ? 1.0 : -1.0;
    worst = std::max(worst, std::abs(pt.Pi(it, thebes::p_index(n, m)) - r[3])/scale);
    worst = std::max(worst, std::abs(pt.Tau(it, thebes::p_index(n, m)) - r[4])/scale);
    if (m > 0) {
      worst = std::max(worst, std::abs(pt.Pi(it, thebes::p_index(n, -m)) - sp*r[3])/scale);
      worst = std::max(worst, std::abs(pt.Tau(it, thebes::p_index(n, -m)) - st*r[4])/scale);
    } else {
      worst = std::max(worst, std::abs(pt.P0(it, n - 1) - r[5]));
    }
  }
  INFO("worst scaled error " << worst);
  // upward recurrence to n = 25 accumulates about 3e-14
  CHECK(worst < 5e-14);
}
