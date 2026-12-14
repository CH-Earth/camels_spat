"""Active workflow helpers; see ../../README.md for the selection policy."""

from config import PACKAGE, SUPPORT, WORK, PROJECT_ROOT, RAW_ROOT


import datetime as dt, json
from identify_station_duplicates import read


def jt(v):
    return json.dumps(v, ensure_ascii=False, separators=(",", ":"))


def winner_key(row):
    latest = dt.date.fromisoformat(
        row.get("last_valid_observation") or row["last_observation"]
    ).toordinal()
    return (
        -int(row.get("valid_measurement_days") or row["measurement_days"]),
        -latest,
        {"local_datasets": 0, "camels": 1, "grdc": 2}[row["dataset_group"]],
        row["source_station_key"],
    )


def write_input(path, data):
    fields = list(dict.fromkeys((k for r in data for k in r))) or [
        "left_source_station_key",
        "right_source_station_key",
        "status",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as f:
        f.write(jt(fields) + "\n")
        for r in data:
            f.write(jt([r.get(k, "") for k in fields]) + "\n")
    return fields


def verify_export(path, data, fields):
    actual = read(path)
    assert len(actual) == len(data)
    for saved, row in zip(actual, data):
        for key in fields:
            value = row.get(key, "")
            if value is None:
                assert saved[key] == ""
            elif isinstance(value, bool):
                assert saved[key] == str(value)
            elif isinstance(value, (int, float)):
                assert float(saved[key]) == float(value), (key, saved[key], value)
            else:
                assert saved[key] == value, (key, saved[key], value)
