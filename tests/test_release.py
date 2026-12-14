"""The release labels agree: the module, the package metadata and the citation."""
import re
from pathlib import Path

import pytest

import rfisher

ROOT = Path(__file__).resolve().parents[1]


def test_the_version_is_the_same_everywhere():
    if not (ROOT / "pyproject.toml").exists():
        pytest.skip("not run from a source tree")
    project = re.search(r'^version = "([^"]+)"', (ROOT / "pyproject.toml").read_text(), re.MULTILINE).group(1)
    assert rfisher.__version__ == project
    citation = ROOT / "CITATION.cff"
    if citation.exists():   # the source distribution carries no citation file
        assert re.search(r'^version: "([^"]+)"', citation.read_text(), re.MULTILINE).group(1) == project
