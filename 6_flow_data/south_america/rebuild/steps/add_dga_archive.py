#!/usr/bin/env python3
"""Add freshly assessed DGA archive products to this run's subdaily source cohort."""

import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from config import PACKAGE, SUPPORT, WORK, PROJECT_ROOT, RAW_ROOT

from pathlib import Path
from collections import defaultdict
import calendar, csv, gzip, hashlib, json, math, os, re, sys
import numpy as np
from dga_quality import stats, historical

V3 = WORK
PROJECT = PROJECT_ROOT
RAW = RAW_ROOT
IMPORTED = V3 / "inputs/dga_subdaily_zip"
BASELINE = WORK
csv.field_size_limit(50_000_000)


def read(p):
    opener = gzip.open if p.suffix == ".gz" else open
    with opener(p, "rt", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write(p, rows):
    fields = list(dict.fromkeys(k for r in rows for k in r))
    opener = gzip.open if p.suffix == ".gz" else open
    with opener(p, "wt", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def savejson(p, v):
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(v, indent=2, ensure_ascii=False) + "\n")


def packed(v):
    return json.dumps(v, ensure_ascii=False, separators=(",", ":"))


def finite_coord(r):
    try:
        return (
            all(math.isfinite(float(r[k])) for k in ["latitude", "longitude"])
            and abs(float(r["latitude"])) <= 90
            and abs(float(r["longitude"])) <= 180
        )
    except (KeyError, TypeError, ValueError):
        return False


def dms(v):
    digits = re.findall(r"\d+(?:\.\d+)?", v or "")
    if not 1 <= len(digits) <= 3:
        return ""
    nums = list(map(float, digits)) + [0, 0]
    if nums[1] >= 60 or nums[2] >= 60:
        return ""
    return str(-(nums[0] + nums[1] / 60 + nums[2] / 3600))


def fallback(code, template, maps, active):
    r = {k: ("[]" if k.endswith("_json") else "") for k in template}
    entries = maps.get(code, [])
    origin = "DGA/inventory/all_stations_inventory.csv"
    values = []
    for m in entries:
        if finite_coord(
            dict(latitude=m.get("val_latitud"), longitude=m.get("val_longitud"))
        ):
            values.append(
                (m["val_latitud"], m["val_longitud"], m.get("gls_estacion", ""), m)
            )
    if not values:
        entries = active.get(code, [])
        origin = "DGA/inventory/active_stations_official_2026-09-25.csv"
        for m in entries:
            lat, lon = dms(m.get("Latitud", "")), dms(m.get("Longitud", ""))
            if finite_coord(dict(latitude=lat, longitude=lon)):
                values.append((lat, lon, m.get("Estación", ""), m))
    positions = {(float(a), float(b)) for a, b, _, _ in values}
    # Repeated exact positions are harmless. Differing positions remain an
    # explicit missing-coordinate exclusion rather than an arbitrary choice.
    chosen = values[0] if len(positions) == 1 else None
    r.update(
        station_id="DGA:station:" + code,
        source="DGA",
        station_code=code,
        national_station_code=code,
        station_name=(
            chosen[2]
            if chosen
            else (
                entries[0].get("gls_estacion", entries[0].get("Estación", ""))
                if entries
                else ""
            )
        ),
        country="Chile",
        entity_type="station",
        station_type="Native discharge gauge",
        dataset_group="local_datasets",
        source_station_key="local_datasets|DGA:station:" + code,
        latitude=chosen[0] if chosen else "",
        longitude=chosen[1] if chosen else "",
        inventory_files=origin if entries else "",
        inventory_files_json=packed([origin] if entries else []),
        source_inventory_metadata_json=packed(
            [
                dict(
                    source_station_id="DGA:station:" + code,
                    inventory_file=origin,
                    metadata=m,
                )
                for m in entries
            ]
        ),
        coordinate_variants_json=packed(sorted(positions)),
        coordinate_source=origin if chosen else "",
        coordinate_datum="Not independently established from these latitude/longitude fields",
        coordinate_recovery_spatial_review_required=bool(chosen),
        metadata_coordinate_conflict=len(positions) > 1,
        inventory_status=(
            entries[0].get("estado_estacion", "Unknown") if entries else "Unknown"
        ),
        source_identifier_type="DGA eight-digit national code; published ZIP check digit retained separately",
        reported_station_code=code,
        physical_station_duplicates_removed=False,
        series_definitions_json="[]",
    )
    return r


def main():
    baseline = read(BASELINE / "audit/raw_source_stations_subdaily.csv.gz")
    old = {r["source_station_key"]: r for r in baseline}
    template = next(r for r in baseline if r["source"] == "DGA")
    maps = defaultdict(list)
    active = defaultdict(list)
    for r in read(RAW / "DGA/inventory/all_stations_inventory.csv"):
        maps[r["cod_estacion"]].append(r)
    for r in read(RAW / "DGA/inventory/active_stations_official_2026-09-25.csv"):
        active[r["Código"]].append(r)
    archive = json.loads((IMPORTED / "partition_complete.json").read_text())
    assessed = read(IMPORTED / "station_assessment.csv")
    changes = []
    extras = []
    for item in assessed:
        code = item["station_code"]
        key = "local_datasets|DGA:station:" + code
        r = dict(old[key]) if key in old else fallback(code, template, maps, active)
        jobs = [
            j
            for j in json.loads(r.get("series_definitions_json") or "[]")
            if j["product"] != "dga_native_instantaneous_discharge_zip"
        ]
        original_cache = (
            V3
            / "work/source_dates"
            / (hashlib.sha256(key.encode()).hexdigest() + ".npz")
        )
        if original_cache.exists():
            with np.load(original_cache, allow_pickle=False) as z:
                previous = {g: z[g].copy() for g in ["daily", "subdaily", "occasional"]}
        else:
            previous = {
                g: np.array([], dtype="int32")
                for g in ["daily", "subdaily", "occasional"]
            }
        with np.load(PROJECT / item["date_mask_path"], allow_pickle=False) as z:
            new = {g: z[g] for g in previous}
        combined = np.union1d(previous["subdaily"], new["subdaily"]).astype("int32")
        previous["subdaily"] = combined
        previous["occasional"] = np.union1d(
            previous["occasional"], new["occasional"]
        ).astype("int32")
        np.savez_compressed(original_cache, **previous)
        cache = (
            V3
            / "work/date_cache"
            / (
                "dga_zip_"
                + hashlib.sha256(
                    (archive["source_zip_sha256"] + code).encode()
                ).hexdigest()
                + ".npz"
            )
        )
        np.savez_compressed(cache, **new)
        product = PROJECT / item["product_path"]
        job = dict(
            path=os.path.relpath(product, RAW),
            product="dga_native_instantaneous_discharge_zip",
            grain="irregular",
            original_grain="irregular",
            classify_native=True,
            native_cadence_classified=True,
            assigned_timestep="subdaily",
            date_column="timestamp",
            value_column="discharge_m3_s",
            nonnegative_discharge_only=True,
            measurement_days=len(new["subdaily"]),
            assigned_valid_measurement_days=len(new["subdaily"]),
            date_group_cache=os.path.relpath(cache, PROJECT),
            assessment_cutoff="2026-12-01",
            unit="m3/s",
            source_archive="DGA/AM006T0027344.zip",
            source_archive_sha256=archive["source_zip_sha256"],
            source_station_code_variants_json=item["original_codes_json"],
        )
        if len(new["subdaily"]):
            jobs.append(job)
        savejson(
            cache.with_suffix(".json"),
            dict(
                definition=job,
                observation_path=os.path.relpath(product, PROJECT),
                date_column="timestamp",
                value_column="discharge_m3_s",
                storage_fallback_to_normalized_copy=False,
                group_valid_days={g: len(new[g]) for g in new},
                source_zip=archive["source_zip"],
                source_zip_sha256=archive["source_zip_sha256"],
            ),
        )
        r.update(stats(combined))
        coords = finite_coord(r)
        modern = r["valid_measurement_days_from_1980"]
        h = historical(combined) if len(combined) and not modern else {}
        r.update(h)
        keep = coords and (
            modern >= 366 or modern == 0 and h.get("historical_window_passes", False)
        )
        reason = (
            "Keep: at least 366 valid measured dates from 1980 onward"
            if keep and modern >= 366
            else (
                "Keep: at least 1827 valid measured dates in a ten-year pre1980 window"
                if keep
                else (
                    "Remove: no valid primary coordinates"
                    if not coords
                    else (
                        "Remove: no valid subdaily measured dates"
                        if not len(combined)
                        else (
                            "Remove: fewer than 366 measured dates from 1980 onward"
                            if modern
                            else "Remove: insufficient historical coverage"
                        )
                    )
                )
            )
        )
        r.update(
            timestep="subdaily",
            assessment_date="2026-12-01",
            selection_result="Keep" if keep else "Exclude",
            selection_reason=reason,
            source_has_valid_coordinates=coords,
            eligible_numeric_and_coordinates=coords and len(combined) > 0,
            selection_rule=(
                "keep_366_valid_days_from_1980"
                if keep and modern >= 366
                else (
                    "keep_1827_valid_days_in_historical_10year_window"
                    if keep
                    else (
                        "remove_no_coordinates"
                        if not coords
                        else "remove_insufficient_timestep_availability"
                    )
                )
            ),
            selection_filter_step=3 if coords and len(combined) else 2,
            post1980_required_measured_days=366,
            historical_required_measured_days=1827,
            availability_checked_before_duplicates=True,
            duplicates_evaluated=False,
            physical_station_duplicates_removed=False,
            has_downloaded_discharge=bool(len(combined)),
            has_daily_data=False,
            has_subdaily_native_data=bool(len(combined)),
            daily_measurement_days=0,
            subdaily_measurement_days=len(combined),
            overlapping_daily_subdaily_days=0,
            has_current_year_data=r["valid_data_in_2026"],
            has_data_from_1980_onward=modern > 0,
            has_five_years_ge_20pct=r["years_ge_20pct"] >= 5,
            passes_pre1980_rule=h.get("historical_window_passes", False),
            series_definitions_json=packed(jobs),
            download_status="user_supplied_DGA_native_zip_plus_preserved_existing_native_products",
            dga_zip_quality_summary_json=packed(item),
            dga_zip_original_codes_json=item["original_codes_json"],
            dga_zip_observed_interval_minutes_json=item[
                "observed_short_interval_minutes_json"
            ],
            quality_notes="Native DGA discharge; source clock and original Q/level strings retained. No level-to-flow calculation or temporal averaging. Invalid/negative/conflicting and identical repeated Q timestamps masked in active Q; raw strings retained. Daily/occasional cadence is not added to the subdaily scope.",
        )
        if key in old:
            old[key] = r
        else:
            extras.append(r)
        changes.append(
            dict(
                station_code=code,
                station_name=r["station_name"],
                source_station_key=key,
                coordinates_available=coords,
                first_valid_observation=r["first_valid_observation"],
                last_valid_observation=r["last_valid_observation"],
                valid_measurement_days=len(combined),
                new_zip_subdaily_dates=len(new["subdaily"]),
                selection_result=r["selection_result"],
                selection_reason=reason,
                original_inventory_entry=key in old
                and not any(x["source_station_key"] == key for x in extras),
                coordinate_source=r.get("coordinate_source", ""),
            )
        )
    unresolved = archive.get("invalid_station_codes", {})
    if unresolved:
        write(
            V3 / "audit/dga_unresolved_source_labels.csv",
            [
                dict(
                    archive_label=label,
                    source_rows=count,
                    source_zip=archive["source_zip"],
                    selection_result="Exclude",
                    selection_reason="Unresolved nonstandard archive station label with no original-provider inventory coordinate match",
                )
                for label, count in unresolved.items()
            ],
        )
    rows = [old[r["source_station_key"]] for r in baseline] + extras
    write(V3 / "audit/raw_source_stations_subdaily.csv.gz", rows)
    filtered = [r for r in rows if r["selection_result"] == "Keep"]
    write(V3 / "audit/filtered_sources_subdaily.csv", filtered)
    write(
        V3 / "audit/removed_sources_subdaily.csv.gz",
        [r for r in rows if r["selection_result"] != "Keep"],
    )
    write(V3 / "audit/dga_subdaily_station_availability.csv", changes)
    savejson(
        V3 / "audit/dga_subdaily_import_summary.json",
        dict(
            source_zip=archive["source_zip"],
            source_zip_sha256=archive["source_zip_sha256"],
            source_rows=archive["rows_read"],
            additional_unresolved_archive_labels=len(unresolved),
            additional_unresolved_archive_rows=sum(unresolved.values()),
            standard_code_source_rows_assessed=archive["rows_read"]
            - sum(unresolved.values()),
            zip_station_codes=len(assessed),
            added_metadata_entries=len(extras),
            qualifying_DGA_stations=sum(
                r["selection_result"] == "Keep" for r in changes
            ),
            excluded_missing_coordinates=sum(
                not r["coordinates_available"] for r in changes
            ),
            excluded_other_availability=sum(
                r["selection_result"] != "Keep" and r["coordinates_available"]
                for r in changes
            ),
            eligible_subdaily_source_entries=len(filtered),
            daily_station_dataset_modified=False,
            source_values_not_averaged=True,
        ),
    )
    print(
        "Updated subdaily source cohort:",
        len(filtered),
        "eligible sources;",
        sum(r["selection_result"] == "Keep" for r in changes),
        "eligible DGA stations",
        flush=True,
    )


if __name__ == "__main__":
    main()
