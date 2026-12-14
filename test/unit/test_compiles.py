"""Every module under lib/ must at least compile (catches e.g. leftover merge-conflict markers)."""
import py_compile
from pathlib import Path

import pytest

LIB = Path(__file__).resolve().parents[2] / "lib"


@pytest.mark.parametrize("path", sorted(LIB.rglob("*.py")), ids=lambda p: str(p.relative_to(LIB)))
def test_module_compiles(path):
    py_compile.compile(str(path), doraise=True)
