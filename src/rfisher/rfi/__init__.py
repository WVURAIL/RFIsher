"""The interferers, by name: one JSON file each in this folder, with its bands in a CSV file beside it.

    dtv       ATSC digital television in North America, 6 MHz channels 14 to 36 and channel 37, the control
    dvbt2_za  DVB-T2 digital television in South Africa, 8 MHz UHF channels 21 to 48 (470 to 694 MHz), in HIRAX's band

To add one, add its files: every NAME.json here is an interferer (INTERFERERS). The same service on other bands, as in
another country, is another interferer. A file holds

    label        a short name, for a figure's title
    description  as a table records it
    source       where the bands and the spectrum come from
    bands        its band file (bands.channels): channel, low_mhz, high_mhz and an optional role. The bands may have any
                 widths and leave gaps
    spectrum     its level across a band: "level", the same at every frequency, or a two-column file, the offset from
                 the band center [MHz] and the relative level (residual.spectrum)
    coherent     true if it is coherent across frequency, false if it is noise-like there
    model        the name a table records for a coherent spectrum (by default one made from NAME)

File names are relative to the folder. The bands say where a forecast is made; the template, how the residual power is
shaped in k. They are chosen apart, so the flat template, which belongs to no interferer, runs on any of them.
"""

import json
from importlib import resources
from typing import NamedTuple

from .. import residual
from ..bands import Band, channels

DEFAULT_RFI = "dtv"
KEYS = {"label", "description", "source", "bands", "spectrum", "coherent"}  # and, optionally, model


class Interferer(NamedTuple):
    """One interferer: what a table records of it, its bands and its template."""

    label: str
    description: str
    bands: list  # of bands.Band
    template: object  # its spectrum's template (residual.spectrum)


def read(folder, name: str) -> Interferer:
    """The interferer NAME of a folder, from its file NAME.json."""
    given = json.loads(folder.joinpath(f"{name}.json").read_text())
    if missing := sorted(KEYS - set(given)):
        raise ValueError(f"{name}.json: an interferer needs {missing}")
    if unknown := sorted(set(given) - KEYS - {"model"}):
        raise ValueError(f"{name}.json: unknown keys {unknown}")
    if given["coherent"] not in (True, False):
        raise ValueError(f"{name}.json: coherent must be true or false")
    level = residual.level if given["spectrum"] == "level" else folder.joinpath(given["spectrum"])
    model = given.get("model", f"coherent-spectrum-v1:{name}")
    return Interferer(
        given["label"],
        given["description"],
        channels(folder.joinpath(given["bands"]), role=name),
        residual.spectrum(level, coherent=given["coherent"], model=model),
    )


INTERFERERS = {
    name: read(resources.files(__name__), name)
    for name in sorted(
        path.name.removesuffix(".json") for path in resources.files(__name__).iterdir() if path.name.endswith(".json")
    )
}


def entry(name: str = DEFAULT_RFI) -> Interferer:
    """The named interferer's entry in INTERFERERS; an unknown name is refused."""
    if name not in INTERFERERS:
        raise ValueError(f"unknown interferer {name!r}; choose one of {sorted(INTERFERERS)}")
    return INTERFERERS[name]


def bands(name: str = DEFAULT_RFI) -> list[Band]:
    """The named interferer's bands."""
    return list(entry(name).bands)


def load_template(spec: str):
    """A template by name, for the command line: "flat", an interferer's name (its spectrum) or
    "package.module:function"."""
    import importlib

    if spec == "flat":
        return residual.unit_power
    if spec in INTERFERERS:
        return INTERFERERS[spec].template
    module, sep, name = spec.partition(":")
    if not sep or not module or not name:
        raise ValueError(f"template {spec!r} must be flat, one of {sorted(INTERFERERS)} or package.module:function")
    template = getattr(importlib.import_module(module), name)
    if not callable(template):
        raise TypeError(f"{spec} is not a function")
    return template
