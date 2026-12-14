#!/usr/bin/env python3
"""Compare freshly measured source availability with the frozen release test cases."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from config import PACKAGE, WORK
import csv, gzip, hashlib, json
import numpy as np

csv.field_size_limit(50_000_000)


def read(p):
    with gzip.open(p, "rt", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def main():
    expected = {
        (r["timestep"], r["source_station_key"]): r
        for r in read(PACKAGE / "tests/expected_source_availability.csv.gz")
    }
    actual = {
        (g, r["source_station_key"]): r
        for g in ["daily", "subdaily"]
        for r in read(WORK / "audit" / f"raw_source_stations_{g}.csv.gz")
    }
    changes = []
    date_checks = 0
    for key in sorted(expected.keys() | actual.keys()):
        e = expected.get(key)
        a = actual.get(key)
        if e is None or a is None:
            changes.append(
                dict(
                    timestep=key[0],
                    source_station_key=key[1],
                    field="source_membership",
                    expected=bool(e),
                    actual=bool(a),
                )
            )
            continue
        fields = {
            "valid_measured_days": "valid_measurement_days",
            "first_date": "first_valid_observation",
            "last_date": "last_valid_observation",
        }
        for old, new in fields.items():
            if str(e[old]) != str(a[new]):
                changes.append(
                    dict(
                        timestep=key[0],
                        source_station_key=key[1],
                        field=old,
                        expected=e[old],
                        actual=a[new],
                    )
                )
        if (e["availability_passed"] == "True") != (a["selection_result"] == "Keep"):
            changes.append(
                dict(
                    timestep=key[0],
                    source_station_key=key[1],
                    field="availability_passed",
                    expected=e["availability_passed"],
                    actual=a["selection_result"],
                )
            )
        if e["date_array_sha256"]:
            path = (
                WORK
                / "work/source_dates"
                / (hashlib.sha256(key[1].encode()).hexdigest() + ".npz")
            )
            with np.load(path, allow_pickle=False) as z:
                d = np.asarray(z[key[0]], dtype="<i4")
            digest = hashlib.sha256(d.tobytes()).hexdigest()
            date_checks += 1
            if digest != e["date_array_sha256"]:
                changes.append(
                    dict(
                        timestep=key[0],
                        source_station_key=key[1],
                        field="measured_date_set",
                        expected=e["date_array_sha256"],
                        actual=digest,
                    )
                )
    out = WORK / "audit/raw_rebuild_availability_changes.csv"
    with out.open("w", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "timestep",
                "source_station_key",
                "field",
                "expected",
                "actual",
            ],
        )
        w.writeheader()
        w.writerows(changes)
    dga_checks = 0
    with (PACKAGE / "tests/expected_dga_records.csv").open() as f:
        for row in csv.DictReader(f):
            h = hashlib.sha256()
            path = (
                WORK
                / "inputs/dga_subdaily_zip/streamflow"
                / (row["station_code"] + ".csv.gz")
            )
            with gzip.open(path, "rb") as source:
                for block in iter(lambda: source.read(4 * 1024 * 1024), b""):
                    h.update(block)
            assert h.hexdigest() == row["uncompressed_csv_sha256"], (
                "Original DGA records changed",
                row["station_code"],
            )
            dga_checks += 1
    report = dict(
        passed=not changes,
        source_timestep_cases=len(expected),
        exact_date_set_checks=date_checks,
        differences=len(changes),
        dga_all_observation_field_files_checked=dga_checks,
        raw_assessment_recomputed=True,
        previous_release_read=False,
    )
    (WORK / "audit/raw_rebuild_availability_validation.json").write_text(
        json.dumps(report, indent=2) + "\n"
    )
    print(json.dumps(report, indent=2), flush=True)
    assert not changes, "Fresh raw-data assessment differs; inspect " + str(out)


if __name__ == "__main__":
    main()
