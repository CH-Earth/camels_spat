#!/usr/bin/env python3
"""Reassess source observations; attach freshly imported DGA and Venezuela data."""

import os

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from config import *
import csv, gzip, hashlib, json, os
import numpy as np
import availability_by_timestep as assessment

original_load = assessment.load_sources


def load_sources():
    rows = original_load()
    world = {
        r["samplingFeatureCode"]: r
        for r in assessment.csv.DictReader(
            (SUPPORT / "venezuela_metadata/station_metadata/World_Stations.csv").open()
        )
        if r["state"] == "Venezuela"
    }
    for item in json.loads(
        (WORK / "inputs/venezuela_recovery/daily_series_registry.json").read_text()
    ):
        m = item["metadata_recovery"]
        k = item["source_station_key"]
        r = rows[k]
        r.update(m)
        code = r["station_code"]
        coords = []
        evidence = []
        for label, lat, lon, url in [
            (
                "Venezuela_Stations.shp attributes",
                m["network_latitude"],
                m["network_longitude"],
                "https://www.hydroshare.org/resource/c949a3dc4da44e42a09f768d370f33ef/",
            ),
            (
                "World_Stations.csv",
                m["world_latitude"],
                m["world_longitude"],
                "https://www.hydroshare.org/resource/990a8fde65ab4d58955591c9ae37d06e/",
            ),
        ]:
            if lat != "" and lon != "":
                p = [float(lat), float(lon)]
                if p not in coords:
                    coords.append(p)
                evidence.append(
                    dict(
                        latitude=p[0],
                        longitude=p[1],
                        coordinate_datum="WGS84 / EPSG:4326",
                        evidence=[dict(path=label, url=url)],
                        origin="Published same-contributor metadata, not independently verified official INAMEH inventory",
                    )
                )
        r.update(
            river=world.get(code, {}).get("River", ""),
            national_station_code="",
            reported_station_code=code,
            station_type="Archived daily discharge",
            coordinate_variants_json=json.dumps(coords),
            metadata_coordinate_conflict=m["coordinate_catalogue_conflict"],
            coordinate_conflict=m["coordinate_catalogue_conflict"],
            coordinate_source=(
                m["coordinate_metadata_file"] if m["coordinates_recovered"] else ""
            ),
            coordinate_recovery_spatial_review_required=m["coordinates_recovered"],
            recovered_source_coordinates_json=json.dumps(evidence),
            recovered_coordinate_max_separation_km=m[
                "coordinate_catalogue_distance_km"
            ],
            source_inventory_metadata_json=json.dumps(
                [
                    dict(
                        source_station_id=r["station_id"],
                        inventory_file="Venezuela contributor metadata",
                        metadata=dict(m, world_station_record=world.get(code, {})),
                    )
                ]
            ),
            _base_jobs=json.loads(item["series_definitions_json"]),
            _new_jobs=[],
        )
    return rows


assessment.load_sources = load_sources
old_product = assessment.Reader.product


def product(self, row, j):
    if "prepared_date_mask" not in j:
        return old_product(self, row, j)
    path = RAW_ROOT / j["path"]
    key, state = self.cache_key(row, j, path)
    target = assessment.CACHE / (key + ".npz")
    with np.load(PROJECT_ROOT / j["prepared_date_mask"], allow_pickle=False) as z:
        groups = {
            g: (
                z[g].copy()
                if g in {"subdaily", "occasional"}
                else np.array([], dtype="int32")
            )
            for g in assessment.GROUPS
        }
    meta = dict(
        status="assessed",
        source_station_key=row["source_station_key"],
        definition=j,
        observation_path=os.path.relpath(path, PROJECT_ROOT),
        date_column="timestamp",
        value_column="discharge_m3_s",
        storage_fallback_to_normalized_copy=False,
        native_cadence_classified=True,
        basis="Fresh original ZIP import with timestamp-level quality checks",
        numeric_dates=len(assessment.union(list(groups.values()))),
        rows_read_or_original_numeric_rows=0,
        explicit_quality_excluded_rows=0,
        group_valid_days={g: len(x) for g, x in groups.items()},
        state=state,
    )
    np.savez_compressed(target, **groups)
    assessment.savejson(target.with_suffix(".json"), meta)
    return groups, meta


assessment.Reader.product = product
if __name__ == "__main__":
    assessment.build(int(os.environ.get("CAMELS_WORKERS", "4")))
