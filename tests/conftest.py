import pytest

from rfisher import inputs, telescopes


@pytest.fixture(scope="session")
def shared():
    """Cosmology, experiment and background, loaded once."""
    cosmo = inputs.cosmology()
    return cosmo, telescopes.experiment(), inputs.background(cosmo)
