"""Apply explicit country corrections while retaining the original reported value."""

from config import PACKAGE, SUPPORT, WORK, PROJECT_ROOT, RAW_ROOT


from functools import lru_cache
from pathlib import Path
import json


@lru_cache(maxsize=1)
def policy():
    path = SUPPORT / "station_country_overrides.json"
    return json.loads(path.read_text())["overrides"] if path.exists() else {}


def apply(row, source_key=None):
    key = source_key or row.get("source_station_key", "")
    correction = policy().get(key)
    if not correction:
        return False
    original = row.get("country", "")
    assert original in {
        correction["country"],
        correction["previous_reported_country"],
    }, (key, original)
    row["original_reported_country"] = (
        row.get("original_reported_country") or correction["previous_reported_country"]
    )
    row["country"] = correction["country"]
    row["country_override_basis"] = correction["basis"]
    return True
