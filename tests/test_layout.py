"""The licence boundary and the import direction of the backend and the seam."""

import ast
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src" / "rfisher"
BAO = SRC / "science" / "bao"
AFL_LINE = "SPDX-License-Identifier: " + "AFL-3.0"  # split so this file does not carry it


def imported_modules(path: Path) -> list[str]:
    """Every module a file imports, relative imports with their leading dots."""
    modules = []
    for node in ast.walk(ast.parse(path.read_text())):
        if isinstance(node, ast.Import):
            modules += [alias.name for alias in node.names]
        elif isinstance(node, ast.ImportFrom):
            modules.append("." * node.level + (node.module or ""))
    return modules


@pytest.mark.parametrize("name", ["radiofisher.py", "results.py"])
def test_the_backend_and_the_seam_import_no_rfisher_module(name):
    found = [m for m in imported_modules(BAO / name) if m.startswith(".") or m.split(".")[0] == "rfisher"]
    assert found == []


def test_only_the_backend_carries_the_afl_licence_line():
    files = [p for folder in ("src", "tests", "tools") for p in (ROOT / folder).rglob("*.py")]
    marked = sorted(p.relative_to(ROOT).as_posix() for p in files if AFL_LINE in p.read_text())
    assert marked == ["src/rfisher/science/bao/radiofisher.py"]
