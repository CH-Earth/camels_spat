"""Resolve generated provenance inside the current build workspace."""

from pathlib import Path
from config import WORK, PROJECT_ROOT

RELEASE = WORK
PROJECT = PROJECT_ROOT


def project_path(value):
    p = Path(value)
    return p if p.is_absolute() else PROJECT / p


def qgis_path(group):
    return (
        WORK / "stations" / group / f"CAMELS-SPAT-SA-data-availability-QGIS_{group}.csv"
    )
