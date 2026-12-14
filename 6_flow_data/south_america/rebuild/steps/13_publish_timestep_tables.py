#!/usr/bin/env python3
"""Publish portable, separate station tables, measured-date summaries and audits."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from config import PACKAGE, SUPPORT, WORK, PROJECT_ROOT, RAW_ROOT

from pathlib import Path
from collections import Counter
import argparse, csv, datetime, gzip, hashlib, json, shutil, sys
import numpy as np

PROJECT = PROJECT_ROOT
V2 = WORK
sys.path.insert(0, str(PACKAGE / "src"))
from station_country_overrides import apply as apply_country_override
from release_paths import qgis_path

csv.field_size_limit(50000000)
CODES = {
    "Argentina": "AR",
    "Bolivia": "BO",
    "Brazil": "BR",
    "Chile": "CL",
    "Colombia": "CO",
    "Ecuador": "EC",
    "French Guiana": "GF",
    "Guyana": "GY",
    "Paraguay": "PY",
    "Peru": "PE",
    "Suriname": "SR",
    "Uruguay": "UY",
    "Venezuela": "VE",
    "NO INFORMADO": "XX",
    "Unknown": "XX",
}


def read(p):
    if not p.exists():
        return []
    opener = gzip.open if p.suffix == ".gz" else open
    with opener(p, "rt", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write(p, rows, fields=None):
    p.parent.mkdir(exist_ok=True, parents=True)
    fields = fields or list(dict.fromkeys(k for r in rows for k in r))
    op = gzip.open if p.suffix == ".gz" else open
    with op(p, "wt", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def dates(k, g):
    p = V2 / "work/source_dates" / (hashlib.sha256(k.encode()).hexdigest() + ".npz")
    with np.load(p, allow_pickle=False) as z:
        return z[g]


def build(groups=("daily", "subdaily")):
    # Rebuild only requested options; preserve the other independent release.
    summary = {}
    totals = [
        r
        for r in read(V2 / "audit/filtering_step_counts.csv")
        if r["timestep"] not in groups
    ]
    counts = [
        r
        for r in read(V2 / "audit/station_counts_by_country_and_timestep.csv")
        if r["timestep"] not in groups
    ]
    annual = [
        r
        for r in read(V2 / "inputs/annual_valid_measured_days_by_timestep.csv.gz")
        if r["timestep"] not in groups
    ]
    source_links = {}
    ina_meta = {
        r["station_id"]: r
        for r in read(RAW_ROOT / "INA/inventory/all_stations_inventory.csv")
    }
    for group in groups:
        base = V2 / "stations" / group
        full = base / "CAMELS-SPAT-SA-stations.csv"
        rows = read(full)
        basic = []
        gis = []
        for r in rows:
            if apply_country_override(r, r["main_source_station_key"]):
                metadata = json.loads(r["main_metadata_json"])
                apply_country_override(metadata)
                r["main_metadata_json"] = json.dumps(metadata, ensure_ascii=False)
            snapshots = [json.loads(r["main_metadata_json"])] + json.loads(
                r["absorbed_station_metadata_json"]
            )
            assert all(
                m["dataset_group"] == "local_datasets"
                and not m["source"].startswith("CAMELS")
                and m["source"] != "GRDC"
                for m in snapshots
            )
            r["dataset_source_policy"] = "national_local_only_v1"
            prefix = CODES[r["country"]]
            code = r["main_station_code"]
            original = code.removeprefix(prefix + "_")
            r.update(
                site_id=r["candidate_id"], id=prefix + "_" + original, timestep=group
            )
            r["dataset_option"] = group
            r["timesteps_available"] = ";".join(
                sorted(
                    {
                        x["definition"]["assigned_timestep"]
                        for x in json.loads(r["all_source_products_json"])
                    }
                )
            )
            r["main_source_qualified_timesteps"] = ";".join(
                sorted(
                    {
                        j["assigned_timestep"]
                        for j in json.loads(r["series_definitions_json"])
                    }
                )
            )
            origin = (
                ina_meta.get(r["main_station_code"], {})
                if r["main_source"] == "INA"
                else {}
            )
            r["main_station_virtual"] = origin.get("real", "").casefold() == "false"
            r["main_station_physical_status_source"] = (
                "INA real=" + origin.get("real", "")
                if origin
                else "Not declared in this field; see source inventory metadata"
            )
            r["country_unconfirmed"] = r["country"] in {"NO INFORMADO", "Unknown", ""}
            for source_key in json.loads(r["confirmed_source_station_keys_json"]):
                source_links.setdefault(source_key, {})[group] = r["site_id"]
            d = dates(r["main_source_station_key"], group)
            n = len(d)
            assert (
                n
                == int(r["valid_measurement_days"])
                == int(r["main_source_valid_measurement_days"])
            )
            first, last = str(d[0].astype("datetime64[D]")), str(
                d[-1].astype("datetime64[D]")
            )
            assert (
                first == r["first_valid_observation"]
                and last == r["last_valid_observation"]
            )
            modern = int((d >= np.datetime64("1980-01-01").astype("int32")).sum())
            assert modern >= 366 or (
                modern == 0 and int(r["historical_window_measured_days"]) >= 1827
            )
            b = {
                k: r[k]
                for k in [
                    "id",
                    "site_id",
                    "latitude",
                    "longitude",
                    "country",
                    "main_source",
                ]
            }
            b.update(
                name=r["station_name"],
                timestep=group,
                timesteps_available=r["timesteps_available"],
                original_station_code=code,
                reported_station_code=r.get("reported_station_code", code),
                source_identifier_type=r.get(
                    "source_identifier_type", "Provider station ID"
                ),
                ana_catalogue_id=r.get("ana_catalogue_id", ""),
                drainage_area_km2=r["drainage_area_km2"],
            )
            main_metadata = json.loads(r["main_metadata_json"])
            recovery_fields = [
                "coordinate_source",
                "coordinate_datum",
                "coordinate_recovery_status",
                "coordinate_recovery_spatial_review_required",
                "recovered_coordinate_max_separation_km",
                "recovered_source_coordinates_json",
                "coordinate_recovery_version",
            ]
            for field in recovery_fields:
                value = main_metadata.get(field, "")
                r[field] = value
                b[field] = value
            if (
                str(r.get("coordinate_recovery_spatial_review_required", "")).lower()
                == "true"
            ):
                r["location_review_required"] = True
                r["spatial_review_status"] = (
                    "Source coordinate variants or datum require outlet checking"
                )
            basic.append(b)
            ys, c = np.unique(
                d.astype("datetime64[D]").astype("datetime64[Y]").astype(int) + 1970,
                return_counts=True,
            )
            for y, k in zip(ys, c):
                annual.append(
                    dict(
                        site_id=r["site_id"],
                        source_station_key=r["main_source_station_key"],
                        timestep=group,
                        country=r["country"],
                        year=int(y),
                        valid_measured_days=int(k),
                        effective_years=int(k) / 365.25,
                    )
                )
            span = int(d[-1] - d[0]) + 1
            x = dict(
                b,
                record_start_date=first,
                record_end_date=last,
                start_year=int(first[:4]),
                end_year=int(last[:4]),
                years_with_data=len(ys),
                valid_measured_days=n,
                effective_years=n / 365.25,
                post1980_valid_measured_days=modern,
                record_span_years=span / 365.25,
                valid_coverage_pct=100 * n / span,
            )
            for p in [10, 20, 80, 90, 95]:
                x[f"years_ge_{p}pct"] = int(r[f"years_ge_{p}pct"])
            x.update(
                years_100pct=int(r["years_100pct"]),
                longest_run_ge_90pct_years=int(r["longest_run_ge_90pct_years"]),
                longest_internal_gap_days=int(r["longest_internal_gap_days"]),
            )
            window = int(
                (
                    (d >= np.datetime64("2000-01-01").astype("int32"))
                    & (d < np.datetime64("2020-01-01").astype("int32"))
                ).sum()
            )
            x.update(
                valid_days_2000_2019=window, effective_years_2000_2019=window / 365.25
            )
            gis.append(x)
        write(full, rows)
        write(base / "CAMELS-SPAT-SA-stations-basic.csv", basic)
        write(qgis_path(group), gis)
        strings = {
            "id",
            "site_id",
            "name",
            "country",
            "main_source",
            "timestep",
            "timesteps_available",
            "original_station_code",
            "reported_station_code",
            "source_identifier_type",
            "ana_catalogue_id",
            "coordinate_source",
            "coordinate_datum",
            "coordinate_recovery_status",
            "coordinate_recovery_spatial_review_required",
            "recovered_source_coordinates_json",
            "coordinate_recovery_version",
        }
        reals = {
            "latitude",
            "longitude",
            "drainage_area_km2",
            "effective_years",
            "record_span_years",
            "valid_coverage_pct",
            "effective_years_2000_2019",
            "recovered_coordinate_max_separation_km",
        }
        (qgis_path(group).with_suffix(".csvt")).write_text(
            ",".join(
                '"'
                + (
                    "String"
                    if k in strings
                    else (
                        "Real"
                        if k in reals
                        else "Date" if k.endswith("_date") else "Integer"
                    )
                )
                + '"'
                for k in gis[0]
            )
            + "\n"
        )
        audit = base / "audit"
        audit.mkdir(exist_ok=True)
        for name in [
            "duplicates_removed.csv",
            "duplicate_candidates_for_review.csv",
            "station_counts_by_country.csv",
            "cr2_dga_source_preference_audit.csv",
        ]:
            shutil.copy2(base / "work/station_catalogue" / name, audit / name)
            if name == "duplicates_removed.csv" and not read(audit / name):
                write(
                    audit / name,
                    [],
                    fields=[
                        "source_station_key",
                        "source",
                        "station_code",
                        "retained_source_station_key",
                        "retained_source",
                        "retained_station_code",
                        "removed_valid_measurement_days",
                        "retained_valid_measurement_days",
                        "removal_reason",
                    ],
                )
        # Country corrections must also reach the published country-count audit.
        previous_counts = {
            x["country"]: x for x in read(audit / "station_counts_by_country.csv")
        }
        input_counts = Counter()
        retained_counts = Counter(r["country"] for r in rows)
        for row in rows:
            for metadata in [json.loads(row["main_metadata_json"])] + json.loads(
                row["absorbed_station_metadata_json"]
            ):
                apply_country_override(metadata)
                input_counts[metadata["country"]] += 1
        revised_counts = []
        template = next(iter(previous_counts.values()))
        for country in sorted(set(input_counts) | set(retained_counts)):
            item = dict(previous_counts.get(country, template))
            item.update(
                country=country,
                input_source_records=input_counts[country],
                deduplicated_station_entries=retained_counts[country],
                absorbed_source_records=input_counts[country]
                - retained_counts[country],
            )
            item["stations_with_location_review"] = sum(
                r["country"] == country
                and str(r.get("location_review_required", "")).lower() == "true"
                for r in rows
            )
            revised_counts.append(item)
        write(audit / "station_counts_by_country.csv", revised_counts)
        s = json.loads(
            (base / "work/station_catalogue/support/summary.json").read_text()
        )
        s["country_counts"] = dict(Counter(r["country"] for r in rows))
        s["stations_needing_location_review"] = sum(
            str(r.get("location_review_required", "")).lower() == "true" for r in rows
        )
        s["coordinate_datum_reviews_added_at_publication"] = sum(
            str(r.get("coordinate_recovery_spatial_review_required", "")).lower()
            == "true"
            and not str(
                json.loads(r["main_metadata_json"]).get(
                    "metadata_coordinate_conflict", ""
                )
            ).lower()
            == "true"
            for r in rows
        )

        summary[group] = s
        for c, n in sorted(Counter(r["country"] for r in rows).items()):
            counts.append(dict(country=c, timestep=group, stations=n))
        raw = []
        with gzip.open(
            V2 / "audit" / f"raw_source_stations_{group}.csv.gz",
            "rt",
            encoding="utf-8",
        ) as f:
            for r in csv.DictReader(f):
                raw.append(r)
        coord = sum(r["source_has_valid_coordinates"] == "True" for r in raw)
        q = sum(r["eligible_numeric_and_coordinates"] == "True" for r in raw)
        kept = sum(r["selection_result"] == "Keep" for r in raw)
        excluded_references = json.loads(
            (V2 / "audit/source_scope_summary.json").read_text()
        )["excluded_reference_inventory_entries"]
        totals.extend(
            [
                dict(
                    timestep=group,
                    step="0. All inventory entries before source scope",
                    remaining=len(raw) + excluded_references - 33,
                    removed=0,
                ),
                dict(
                    timestep=group,
                    step="1. National/local providers only",
                    remaining=len(raw) - 33,
                    removed=excluded_references,
                ),
                dict(
                    timestep=group,
                    step="1b. Resolve ANA catalogue identities (33 additional entries; no products duplicated)",
                    remaining=len(raw),
                    removed=0,
                    added=33,
                ),
                dict(
                    timestep=group,
                    step="2a. Primary coordinates",
                    remaining=coord,
                    removed=len(raw) - coord,
                ),
                dict(
                    timestep=group,
                    step="2b. Eligible measured dates in this timestep",
                    remaining=q,
                    removed=coord - q,
                ),
                dict(
                    timestep=group,
                    step="3. Independent availability requirement",
                    remaining=kept,
                    removed=q - kept,
                ),
                dict(
                    timestep=group,
                    step="4. Confirmed automatic cross-source duplicates",
                    remaining=s.get("manual_review_summary", {}).get(
                        "before_stations", len(rows)
                    ),
                    removed=kept
                    - s.get("manual_review_summary", {}).get(
                        "before_stations", len(rows)
                    ),
                ),
            ]
        )
        if s.get("manual_review_applied"):
            totals.append(
                dict(
                    timestep=group,
                    step="5. Applied human duplicate review",
                    remaining=len(rows),
                    removed=s["manual_review_summary"]["station_identity_reductions"],
                )
            )
        assert kept - len(rows) == s["absorbed_source_records"]
        paths = [
            full,
            base / "CAMELS-SPAT-SA-stations-basic.csv",
            qgis_path(group),
            qgis_path(group).with_suffix(".csvt"),
        ] + list(audit.glob("*.csv"))
        (base / "SHA256SUMS.txt").write_text(
            "".join(sha(p) + "  " + str(p.relative_to(base)) + "\n" for p in paths)
        )
    for option in ["daily", "subdaily"]:
        for station in read(V2 / "stations" / option / "CAMELS-SPAT-SA-stations.csv"):
            for key in json.loads(station["confirmed_source_station_keys_json"]):
                source_links.setdefault(key, {})[option] = station["site_id"]
    write(
        V2 / "audit/stations_present_in_both_timesteps.csv",
        [
            dict(
                source_station_key=k,
                daily_site_id=v["daily"],
                subdaily_site_id=v["subdaily"],
                basis="Same provider and same source station identity; no observations or station rows merged across timesteps",
            )
            for k, v in sorted(source_links.items())
            if "daily" in v and "subdaily" in v
        ],
    )
    write(V2 / "audit/filtering_step_counts.csv", totals)
    write(
        V2 / "audit/station_counts_by_country_and_timestep.csv",
        counts,
    )
    write(
        V2 / "inputs/annual_valid_measured_days_by_timestep.csv.gz",
        annual,
    )
    (V2 / "audit/final_timestep_summary.json").write_text(
        json.dumps({g: summary[g] for g in ["daily", "subdaily"]}, indent=2)
    )
    print(
        json.dumps(
            {
                g: {
                    k: s[k]
                    for k in [
                        "input_source_records",
                        "station_identities",
                        "absorbed_source_records",
                        "review_source_pairs",
                        "country_counts",
                    ]
                }
                for g, s in summary.items()
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--groups",
        nargs="+",
        choices=["daily", "subdaily"],
        default=["daily", "subdaily"],
    )
    build(parser.parse_args().groups)
