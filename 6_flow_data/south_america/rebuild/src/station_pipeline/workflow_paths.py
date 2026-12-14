"""Resolve all inputs and outputs without machine-specific absolute paths.

Source files are always read beneath CAMELS_DATA_ROOT. Generated files live
beneath this release directory; original observations are never rewritten.
"""

import os
from config import PACKAGE, SUPPORT, WORK, PROJECT_ROOT, RAW_ROOT


from pathlib import Path
import os

RELEASE = WORK
BASE = Path(os.environ.get("CAMELS_RELEASE_DIR", WORK)).resolve()
ROOT = RAW_ROOT
RAW = BASE / "work" / "raw_station_tables"
FILTERED = BASE / "work" / "filtered_station_tables"
DEDUP = BASE / "work" / "station_catalogue"
DIAGNOSTICS = BASE / "work" / "diagnostics"


def table_path(raw_output, name):
    raw_output = Path(raw_output).resolve()
    if raw_output == RAW and name.endswith("_filtered_stations"):
        return FILTERED / (name + ".csv")
    return raw_output / (name + ".csv")


def relative(path, base):
    return os.path.relpath(path, base)


def relative_to_root(path):
    """A portable path reference, including outputs outside the observation root."""
    return Path(os.path.relpath(path, ROOT))
