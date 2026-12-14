"""Resolve migrated discharge paths without importing the legacy GIS package.

Configuration paths are relative to the repository root. PROJECT_ROOT remains
its parent so source provenance paths retain their original interpretation.
"""

from pathlib import Path
import json
import os

PACKAGE = Path(__file__).resolve().parents[1]
SUPPORT = PACKAGE / "inputs"
REPOSITORY_ROOT = next(
    (parent for parent in PACKAGE.parents if (parent / "0_config/discharge_south_america.json").is_file()),
    PACKAGE.parent,
)
PROJECT_ROOT = REPOSITORY_ROOT.parent
TEMPLATE = PACKAGE.parent / "release_template"
if not TEMPLATE.is_dir():
    TEMPLATE = PACKAGE.parent  # Self-contained exported release layout.
CONFIG_PATH = Path(os.environ.get(
    "CAMELS_SA_CONFIG",
    REPOSITORY_ROOT / "0_config/discharge_south_america.json"
    if (REPOSITORY_ROOT / "0_config/discharge_south_america.json").is_file()
    else PACKAGE.parent / "discharge_build_config.json",
)).expanduser().resolve()


def load_settings(path=CONFIG_PATH):
    """Read settings without creating directories or changing inputs."""
    with Path(path).open(encoding="utf-8") as handle:
        settings = json.load(handle)
    for key in ["raw_root", "workspace", "release", "metadata_root", "project_root"]:
        if key not in settings:
            continue
        value = Path(settings[key]).expanduser()
        settings[key] = (REPOSITORY_ROOT / value).resolve() if not value.is_absolute() else value.resolve()
    if not isinstance(settings["workers"], int) or settings["workers"] < 1:
        raise ValueError("workers must be a positive integer")
    return settings


SETTINGS = load_settings()
PROJECT_ROOT = SETTINGS.get("project_root", PROJECT_ROOT)
RAW_ROOT = Path(os.environ.get("CAMELS_DATA_ROOT", SETTINGS["raw_root"])).expanduser().resolve()
WORK = Path(os.environ.get("CAMELS_BUILD_ROOT", SETTINGS["workspace"])).expanduser().resolve()
RELEASE_ROOT = Path(os.environ.get("CAMELS_REBUILD_OUTPUT", SETTINGS["release"])).expanduser().resolve()


def validate_destinations(raw, work, output):
    """Keep generated trees separate from source code, archives, and each other."""
    raw, work, output = (Path(p).resolve() for p in (raw, work, output))
    protected = [raw, REPOSITORY_ROOT, PROJECT_ROOT / "v4", PROJECT_ROOT / "v3"]
    for dest in [work, output]:
        for original in protected:
            if dest == original or dest.is_relative_to(original) or original.is_relative_to(dest):
                raise ValueError(f"Generated destination overlaps protected input: {dest}")
    if work == output or work.is_relative_to(output) or output.is_relative_to(work):
        raise ValueError("Workspace and release must be separate directories")


validate_destinations(RAW_ROOT, WORK, RELEASE_ROOT)
