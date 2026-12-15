"""The telescope registry: experiment() is a copy of a telescope's plain description with the retained hours set."""
import pytest
from scipy.constants import Julian_year, hour, mega

from rfisher import telescopes
from rfisher.telescopes import chime


def test_one_retained_year():
    assert telescopes.experiment()["ttot"] == Julian_year * mega
    assert telescopes.experiment(100.0)["ttot"] == 100.0 * hour * mega


def test_unknown_baselines_are_refused():
    with pytest.raises(ValueError, match="unknown baselines"):
        telescopes.experiment(baselines="intra")


@pytest.mark.parametrize("hours", [0, -1, float("nan"), float("inf")])
def test_invalid_exposure_is_refused(hours):
    with pytest.raises(ValueError, match="hours"):
        telescopes.experiment(hours)


def test_an_unknown_telescope_is_refused():
    with pytest.raises(ValueError, match="telescope"):
        telescopes.experiment(telescope="nope")
    with pytest.raises(ValueError, match="telescope"):
        telescopes.describe("nope")
    assert telescopes.describe("chime", "all") == "CHIME (CHIME Overview), all baselines"
    assert telescopes.experiment(hours=10.0)["ttot"] == pytest.approx(10.0 * hour * mega)
    with pytest.raises(ValueError, match="telescope"):   # the nominal arrays are not part of RFIsher
        telescopes.experiment(telescope="chord")


def test_a_telescope_is_plain_data():
    """experiment() is a copy of the telescope's dict with the retained hours set; the dict is untouched."""
    expt = telescopes.experiment(baselines="all")
    assert {k: v for k, v in expt.items() if k != "ttot"} == {k: v for k, v in telescopes.EXPERIMENTS["chime"].items()
                                                               if k != "ttot"}
    assert expt is not telescopes.EXPERIMENTS["chime"]
    assert telescopes.EXPERIMENTS["chime"] == {**chime.CHIME, **telescopes.SURVEY}
    assert set(telescopes.EXPERIMENTS) == set(telescopes.TELESCOPES)
