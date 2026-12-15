import pytest

from rfisher import cosmologies, telescopes


@pytest.fixture(scope="session")
def shared():
    """Cosmology, experiment and background, loaded once."""
    cosmo = cosmologies.cosmology()
    return cosmo, telescopes.experiment(), cosmologies.background(cosmo)
