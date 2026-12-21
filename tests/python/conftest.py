import os
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
REF = ROOT/"tests"/"reference"

# PYTHEBES_BUILD names the build/python folder of a CMake build, which is tested instead of an installed thebes; without it, an
# installed thebes is tested, or else the one in build/python
if os.environ.get("PYTHEBES_BUILD"):
    sys.path.insert(0, os.environ["PYTHEBES_BUILD"])
else:
    try:
        import thebes  # noqa: F401
    except ImportError:
        sys.path.insert(0, str(ROOT/"build"/"python"))


@pytest.fixture(scope="session")
def ref():
    return REF
