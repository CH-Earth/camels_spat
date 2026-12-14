"""Enforce the national/local-only scientific cohort at every release boundary."""

from config import PACKAGE, SUPPORT, WORK, PROJECT_ROOT, RAW_ROOT


VERSION = "national_local_only_v1"


def allowed(row):
    source = str(row.get("source", "")).upper()
    return (
        row.get("dataset_group", row.get("group")) == "local_datasets"
        and not source.startswith("CAMELS")
        and source != "GRDC"
    )


def assert_allowed(row):
    assert allowed(row), (
        "Reference source is outside the dataset",
        row.get("source_station_key", row.get("key")),
        row.get("source"),
    )
