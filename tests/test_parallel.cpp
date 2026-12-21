#include <catch2/catch_test_macros.hpp>
#include <thread>

#include "thebes/parallel.hpp"

TEST_CASE("the thread count applies to calls from any thread", "[meta]") {
  thebes::set_num_threads(0);
  const int all = thebes::thread_count();
  REQUIRE(all >= 1);
  thebes::set_num_threads(3);
  int seen = 0;
  std::thread([&] { seen = thebes::thread_count(); }).join();
#ifdef THEBES_HAVE_OPENMP
  REQUIRE(seen == 3);
#else
  REQUIRE(seen == 1);
#endif
  thebes::set_num_threads(-2);
  REQUIRE(thebes::thread_count() == all);
}
