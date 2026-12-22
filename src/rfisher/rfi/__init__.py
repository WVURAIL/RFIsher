"""The interferers, by name: one JSON file each in this folder, with its bands in a CSV file beside it.

    dtv       ATSC digital television in North America, 6 MHz channels 14 to 36 and channel 37, the control
    dvbt2_za  DVB-T2 digital television in South Africa, 8 MHz UHF channels 21 to 48 (470 to 694 MHz), in HIRAX's band

Every NAME.json here is an interferer (INTERFERERS). Any other is an interferer file of the same form (load), and
every function here takes a name, the path of an interferer file or an Interferer. The same service on other bands,
as in another country, is another interferer. A file holds

    label        a short name, for a figure's title
    description  as a table records it
    source       where the bands and the spectrum come from
    bands        its band file (bands.channels): channel, low_mhz, high_mhz and an optional role. The bands may have any
                 widths and leave gaps
    spectrum     its level across a band: "level", the same at every frequency, or a two-column file, the offset from
                 the band center [MHz] and the relative level (residual.spectrum)
    coherent     true if it is coherent across frequency, false if it is noise-like there
    model        the name a table records for a coherent spectrum (by default one made from NAME); not the flat
                 template's name, residual.MODEL

File names are relative to the file's folder, or absolute. The file's name, NAME.json, names the interferer: NAME is the
role of its bands and the default model. The bands say where a forecast is made; the template, how the residual power
is shaped in k. They are chosen apart, so the flat template, which belongs to no interferer, runs on any of them.
"""

import json
import os
from importlib import resources
from pathlib import Path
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
    source: str | None = None  # the interferer file it was read from (load), if any


def read(folder, name: str) -> Interferer:
    """The interferer NAME of a folder, from its file NAME.json."""
    given = json.loads(folder.joinpath(f"{name}.json").read_text())
    if not isinstance(given, dict):
        raise TypeError(f"{name}.json: an interferer file is a JSON object")
    if missing := sorted(KEYS - set(given)):
        raise ValueError(f"{name}.json: an interferer needs {missing}")
    if unknown := sorted(set(given) - KEYS - {"model"}):
        raise ValueError(f"{name}.json: unknown keys {unknown}")
    if given["coherent"] not in (True, False):
        raise ValueError(f"{name}.json: coherent must be true or false")
    level = residual.level if given["spectrum"] == "level" else folder.joinpath(given["spectrum"])
    model = given.get("model", f"coherent-spectrum-v1:{name}")
    if given["coherent"] and model == residual.MODEL:
        raise ValueError(f"{name}.json: model {model!r} is the flat template's name; a coherent spectrum takes another")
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


def load(path: str | os.PathLike) -> Interferer:
    """The interferer of an interferer file outside the package, NAME.json; its files are relative to it."""
    path = Path(path).resolve()
    if path.suffix != ".json":
        raise ValueError(f"{path.name}: an interferer file is named NAME.json")
    try:
        return read(path.parent, path.stem)._replace(source=str(path))
    except OSError as error:
        raise ValueError(f"{path.name}: cannot read the interferer or its files ({error})") from None
    except json.JSONDecodeError as error:
        raise ValueError(f"{path.name}: {error}") from None
    except TypeError as error:
        raise ValueError(str(error)) from None


def entry(name: str | os.PathLike | Interferer = DEFAULT_RFI) -> Interferer:
    """The interferer: a name in INTERFERERS, else the path of an interferer file (load); an Interferer is returned
    as given. An unknown name is refused."""
    if isinstance(name, Interferer):
        return name
    if isinstance(name, str) and name in INTERFERERS:
        return INTERFERERS[name]
    if isinstance(name, (str, os.PathLike)) and Path(name).is_file():
        return load(name)
    if isinstance(name, os.PathLike) or (isinstance(name, str) and name.endswith(".json")):
        raise ValueError(f"no interferer file {str(name)!r}")
    raise ValueError(f"unknown interferer {name!r}; choose one of {sorted(INTERFERERS)} or give an interferer file")


def resolve(name: str | os.PathLike | Interferer = DEFAULT_RFI) -> str | Interferer:
    """The interferer as a table passes it on: a name in INTERFERERS stays a name, an Interferer stays itself and an
    interferer file is read once into its Interferer."""
    if isinstance(name, str) and name in INTERFERERS:
        return name
    return entry(name)


def label(name: str | os.PathLike | Interferer = DEFAULT_RFI) -> str:
    """The interferer's name as a table records it: its name in INTERFERERS, its file's name, or its label."""
    if isinstance(name, str) and name in INTERFERERS:
        return name
    given = entry(name)
    shipped = [key for key, i in INTERFERERS.items() if i is given]
    if shipped:
        return shipped[0]
    return given.label if given.source is None else Path(given.source).name


def bands(name: str | os.PathLike | Interferer = DEFAULT_RFI) -> list[Band]:
    """The interferer's bands."""
    return list(entry(name).bands)


def load_template(spec: str):
    """A template by name, for the command line: "flat", an interferer's name or file (its spectrum) or
    "package.module:function"."""
    import importlib

    if spec == "flat":
        return residual.unit_power
    if spec in INTERFERERS:
        return INTERFERERS[spec].template
    if spec.endswith(".json"):
        return entry(spec).template
    module, sep, name = spec.partition(":")
    if not sep or not module or not name:
        raise ValueError(
            f"template {spec!r} must be flat, one of {sorted(INTERFERERS)}, an interferer file "
            "or package.module:function"
        )
    template = getattr(importlib.import_module(module), name)
    if not callable(template):
        raise TypeError(f"{spec} is not a function")
    return template
