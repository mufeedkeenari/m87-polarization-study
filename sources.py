"""Fetch and verify the four public EHT M87 SR2 visibility files for 2017-04-11."""

import argparse
import hashlib
import tempfile
from pathlib import Path
from urllib.parse import quote
from urllib.request import urlopen


RELEASE = "https://raw.githubusercontent.com/eventhorizontelescope/2023-D01-01/b71399714fdfe13579c741075d757b4ce65fd3d1"
SUFFIXES = {
    "HOPS": "hops_ALMArot",
    "CASA": "casa_EVPA_rotation+dcal+ampscale+netcal+10s-avg+RLgain-amp",
}
HASHES = {
    ("HOPS", "hi"): "184c203e275b0abd13ef8112148cec60d4304c7d841ba051de8d088cbf64b842",
    ("HOPS", "lo"): "cdfb0dff2da40ecb7914160c80446d7584b1708e44cccd3fe30b25447c1324fd",
    ("CASA", "hi"): "7bc1d6e32a20b50464ef6e065e6a4930ee54fb553b6c123805dc62827c5efc3a",
    ("CASA", "lo"): "66d484195999d98e5bd6bd76495914c69f4b7e9783c539d641144eff36c94f9b",
}


def filename(pipeline, band):
    return f"SR2_M87_2017_101_{band}_{SUFFIXES[pipeline]}.uvfits"


def verify(contents, expected, name):
    actual = hashlib.sha256(contents).hexdigest()
    if actual != expected:
        raise ValueError(f"SHA-256 mismatch for {name}: expected {expected}, found {actual}")


def observation_paths(directory):
    """Return verified local paths indexed by (pipeline, band), without network access."""
    paths = {}
    for (pipeline, band), expected in HASHES.items():
        path = Path(directory) / filename(pipeline, band)
        if not path.is_file():
            raise FileNotFoundError(f"Missing {path}. Run: python sources.py --data \"{directory}\"")
        verify(path.read_bytes(), expected, path.name)
        paths[pipeline, band] = path
    return paths


def fetch(directory):
    """Download missing files and validate each file against the pinned release."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    for (pipeline, band), expected in HASHES.items():
        name = filename(pipeline, band)
        destination = directory / name
        if destination.exists():
            verify(destination.read_bytes(), expected, name)
        else:
            url = f"{RELEASE}/{pipeline.lower()}_data/April11/{quote(name)}"
            with urlopen(url, timeout=60) as response:
                contents = response.read()
            verify(contents, expected, name)
            with tempfile.TemporaryDirectory(dir=directory) as staging:
                temporary = Path(staging) / name
                temporary.write_bytes(contents)
                temporary.replace(destination)
        print(f"Verified {name}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path("data"), help="UVFITS directory (default: data)")
    fetch(parser.parse_args().data)
