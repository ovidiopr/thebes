#include "thebes/version.hpp"

#include "thebes/thebes_c.h"

namespace thebes {

const char* version() { return THEBES_VERSION_STRING; }

int abi_version() { return THEBES_ABI_VERSION; }

}  // namespace thebes
