"""The README's own-forecast example runs and agrees with the covariance computed directly."""

import contextlib
import io
import re
from pathlib import Path

import numpy as np

README = Path(__file__).resolve().parents[1] / "README.md"


def example_code() -> str:
    text = README.read_text(encoding="utf-8")
    match = re.search(r"<!-- example: own-forecast -->\n```python\n(.*?)```", text, re.DOTALL)
    assert match, "README lost its own-forecast example"
    return match.group(1)


def test_own_forecast_example():
    scope = {}
    with contextlib.redirect_stdout(io.StringIO()):
        exec(compile(example_code(), "README.md", "exec"), scope)  # noqa: S102 (the README's own example)
    F, result = scope["F"], scope["result"]
    covariance = np.linalg.inv(F[:2, :2])
    bias = covariance @ F[:2, 2]
    sigma = np.sqrt(covariance[0, 0])
    assert np.isclose(result["sigma"], sigma, rtol=1e-12)
    assert np.isclose(result["a_tol"], sigma / abs(bias[0]), rtol=1e-12)


def test_target_tolerance_is_exported():
    import rfisher
    from rfisher.science.bao.tolerance import target_tolerance

    assert rfisher.target_tolerance is target_tolerance
    assert "target_tolerance" in rfisher.__all__
