#include <catch2/catch_test_macros.hpp>
#include <string>

#include "thebes/thebes_c.h"
#include "thebes/types.hpp"
#include "thebes/version.hpp"

TEST_CASE("version strings", "[meta]") {
  const std::string v = std::to_string(THEBES_VERSION_MAJOR) + "." + std::to_string(THEBES_VERSION_MINOR) + "." +
                        std::to_string(THEBES_VERSION_PATCH);
  REQUIRE(std::string(thebes::version()) == v);
  REQUIRE(std::string(THEBES_VERSION_STRING) == v);
  REQUIRE(thebes::abi_version() == THEBES_ABI_VERSION);
}

TEST_CASE("Tensor3 is column-major like MATLAB", "[types]") {
  thebes::Tensor3d t(2, 3, 4);
  t(1, 2, 3) = 5.0;
  REQUIRE(t.data()[1 + 2*(2 + 3*3)] == 5.0);
  REQUIRE(t.slice(3)(1, 2) == 5.0);
}
