"""Restore source-reported coordinates and add the November 2026 recovery inputs.

Only the explicit same-provider evidence is used. Reference coordinates are not
imported. Historical and telemetry positions remain distinct provenance, and
uncertain datum/outlet positions are marked for spatial inspection.
"""

import os
from config import PACKAGE, SUPPORT, WORK, PROJECT_ROOT, RAW_ROOT


from pathlib import Path
import copy, json, math, os

V2 = WORK
INPUT = V2 / "inputs/provider_recovery"
VERSION = "same_source_coordinate_recovery_2026_11_28"


def distance(a, b):
    a, b, c, d = map(
        math.radians, [a["latitude"], a["longitude"], b["latitude"], b["longitude"]]
    )
    return 12742.0176 * math.asin(
        min(
            1,
            math.sqrt(
                math.sin((a - c) / 2) ** 2
                + math.cos(a) * math.cos(c) * math.sin((b - d) / 2) ** 2
            ),
        )
    )


def preferred(candidates, source, timestep):
    # Choose an actual source position, never a coordinate average.
    patterns = (
        ["telemetric_stations.csv", "all_stations_hidroweb.csv"]
        if source == "HIDROWEB" and timestep == "subdaily"
        else (
            ["all_stations_hidroweb.csv", "brazil_fluviometric_stations.csv"]
            if source == "HIDROWEB"
            else (
                [
                    "phisis_stations_source_attributes.csv",
                    "hydrological_stations_inventory.csv",
                ]
                if source == "SENAMHI_PERU"
                else [
                    "downloaded_streamflow_stations.csv",
                    "all_stations_inventory.csv",
                ]
            )
        )
    )

    def rank(c):
        paths = [e["path"] for e in c["evidence"]]
        priority = min(
            [
                i
                for i, p in enumerate(patterns)
                if any(s.endswith("/" + p) for s in paths)
            ]
            or [len(patterns)]
        )
        return priority, c["latitude"], c["longitude"]

    return min(candidates, key=rank)


def apply(rows):
    if not (INPUT / "same_source_coordinate_evidence.json").exists():
        return rows
    evidence = json.loads((INPUT / "same_source_coordinate_evidence.json").read_text())
    for row in rows.values():
        e = evidence.get(row["station_id"])
        if not e:
            continue
        candidates = e["original_source_coordinate_candidates"]
        spread = max(
            (distance(a, b) for a in candidates for b in candidates), default=0
        )
        row["coordinate_recovery_version"] = VERSION
        row["recovered_source_coordinates_json"] = json.dumps(
            candidates, ensure_ascii=False
        )
        row["recovered_coordinate_max_separation_km"] = spread
        if spread > 20:
            row["coordinate_recovery_status"] = (
                "Not applied: conflicting original positions more than 20 km apart"
            )
            continue
        positions = {
            g: preferred(candidates, row["source"], g) for g in ["daily", "subdaily"]
        }
        row["recovered_primary_by_timestep_json"] = json.dumps(
            positions, ensure_ascii=False
        )
        row["latitude"], row["longitude"] = (
            positions["daily"]["latitude"],
            positions["daily"]["longitude"],
        )
        row["coordinate_recovery_status"] = (
            "Restored from original same-provider metadata"
        )
        row["coordinate_conflict"] = spread > 1
        row["metadata_coordinate_conflict"] = spread > 1
        row["coordinate_recovery_spatial_review_required"] = (
            spread > 1 or row["source"] == "DGA"
        )
        # Keep the original variant field and append the complete evidence separately.
        row["coordinate_datum"] = positions["daily"]["coordinate_datum"]
        row["coordinate_source"] = json.dumps(
            positions["daily"]["evidence"], ensure_ascii=False
        )
    for record in json.loads((INPUT / "additional_source_records.json").read_text()):
        row = copy.deepcopy(record)
        for job in row.get("_new_jobs", []):
            original_name = Path(job["path"]).name
            job["path"] = os.path.relpath(
                SUPPORT
                / "provider_recovery/timeseries/daily"
                / row["source"]
                / original_name,
                RAW_ROOT,
            )
        # A river name absent from the downloaded publisher fields remains unknown.
        row["river"] = ""
        assert row["source_station_key"] not in rows
        rows[row["source_station_key"]] = row
    return rows


def position_for_timestep(row, timestep):
    encoded = row.get("recovered_primary_by_timestep_json")
    if not encoded:
        return {}
    point = json.loads(encoded)[timestep]
    return dict(
        latitude=point["latitude"],
        longitude=point["longitude"],
        coordinate_datum=point["coordinate_datum"],
        coordinate_source=json.dumps(point["evidence"], ensure_ascii=False),
    )
