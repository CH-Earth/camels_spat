#!/usr/bin/env python3
"""Publish clean v4 tables from this run's raw-data assessment and identities."""
from pathlib import Path
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
import calendar, csv, gzip, hashlib, json, math, os, re, shutil, sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from config import PACKAGE, SUPPORT, WORK, PROJECT_ROOT, TEMPLATE
import unicodedata, subprocess

PROJECT = PROJECT_ROOT
SRC = WORK
OUT = Path(os.environ["CAMELS_REBUILD_OUTPUT"])
PLOT = OUT / "plots_v4_standalone"
csv.field_size_limit(50_000_000)


def read(p):
    op = gzip.open if p.suffix == ".gz" else open
    with op(p, "rt", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write(p, rows, fields=None):
    p.parent.mkdir(parents=True, exist_ok=True)
    fields = fields or list(rows[0])
    op = gzip.open if p.suffix == ".gz" else open
    with op(p, "wt", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def packed(x):
    return json.dumps(x, ensure_ascii=False, separators=(",", ":"), allow_nan=False)


def js(x, default=None):
    if x in ["", None]:
        return default if default is not None else []
    return json.loads(x)


def true(x):
    return x is True or str(x).lower() == "true"


def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(4 * 1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def number(x):
    try:
        n = float(x)
        return n if math.isfinite(n) else ""
    except (ValueError, TypeError):
        return ""


def compact_ref(value):
    if not value:
        return ""
    try:
        records = json.loads(value)
        if isinstance(records, list):
            return "; ".join(
                dict.fromkeys(
                    compact_ref(z.get("path", ""))
                    for z in records
                    if isinstance(z, dict)
                )
            )
    except (ValueError, TypeError):
        pass
    if value.startswith(("http://", "https://")):
        return value
    return "; ".join(Path(z.strip()).name for z in str(value).split(";") if z.strip())


def original_provider(m):
    return m.get("original_data_provider") or "; ".join(
        js(m.get("ana_original_providers_json"))
    )


def reported_positions(m):
    return [
        dict(
            latitude=number(p.get("latitude")),
            longitude=number(p.get("longitude")),
            datum=p.get("coordinate_datum", ""),
            references=[
                dict(file=compact_ref(e.get("path", "")), url=e.get("url", ""))
                for e in p.get("evidence", [])
            ],
        )
        for p in js(m.get("recovered_source_coordinates_json"))
    ]


def compact_metadata(m):
    return dict(
        source=m["source"],
        source_station_id=m["station_code"],
        reported_station_code=m.get("reported_station_code", ""),
        national_station_id=m.get("national_station_code", ""),
        identifier_type=m.get("source_identifier_type", ""),
        source_id_aliases=js(m.get("ana_station_code_aliases_json")),
        original_provider=original_provider(m),
        name=m["station_name"],
        country=m["country"],
        latitude=number(m.get("latitude")),
        longitude=number(m.get("longitude")),
        river=m.get("river", ""),
        elevation_m=number(m.get("elevation_m")),
        drainage_area_km2=number(m.get("drainage_area_km2")),
        inventory_status=m.get("inventory_status", ""),
        start_date=m.get("first_valid_observation", m.get("first_observation", "")),
        end_date=m.get("last_valid_observation", m.get("last_observation", "")),
        valid_measured_days=int(
            m.get("valid_measurement_days") or m.get("measurement_days") or 0
        ),
        coordinate_datum=m.get("coordinate_datum", ""),
        coordinate_source=compact_ref(m.get("coordinate_source", "")),
        coordinate_variants=js(m.get("coordinate_variants_json")),
        other_reported_positions=reported_positions(m),
        coordinate_reference_url=m.get("coordinate_metadata_url", ""),
        source_url=m.get("source_url", ""),
    )


def product_type(x):
    j = js(x["definition_json"])
    name = x["product"].lower()
    field = j["value_column"].lower()
    if "daily_max" in name or "bulk_daily_max" in name:
        stat = "daily_maximum"
    elif "daily_min" in name or "bulk_daily_min" in name:
        stat = "daily_minimum"
    elif (
        "daily_mean" in name or name.startswith("var_40_") or field == "val_vazaomedia"
    ):
        stat = "daily_mean"
    elif "instantaneous" in name:
        stat = "instantaneous"
    else:
        stat = "unspecified"
    flow = (
        "naturalized"
        if "natural" in field or "naturalized" in name
        else "river_discharge"
    )
    if x["source"] == "ONS":
        assert field in {"val_vazaomedia", "val_vazaonatural"}
    return stat, flow


def field_types(p, rows):
    integers = {
        "valid_measured_days",
        "years_with_data",
        "start_year",
        "end_year",
        "longest_internal_gap_days",
        "product_count",
        "years_ge_10pct",
        "years_ge_20pct",
        "years_ge_80pct",
        "years_ge_90pct",
        "years_ge_95pct",
        "years_100pct",
        "longest_run_ge_90pct_years",
        "valid_measured_days_from_1980",
        "row_count",
    }
    real = {
        "latitude",
        "longitude",
        "elevation_m",
        "drainage_area_km2",
        "effective_years",
        "record_span_years",
        "valid_coverage_pct",
    }
    types = []
    for key in rows[0]:
        kind = (
            "Integer"
            if key in integers or key.startswith("valid_days_")
            else (
                "Real"
                if key in real or key.startswith("effective_years_")
                else (
                    "Date"
                    if key
                    in {
                        "start_date",
                        "end_date",
                        "record_start_date",
                        "record_end_date",
                    }
                    else "String"
                )
            )
        )
        types.append('"' + kind + '"')
    p.with_suffix(".csvt").write_text(",".join(types) + "\n")


def fingerprint(rows):
    return hashlib.sha256(packed(sorted(rows)).encode()).hexdigest()


def main():
    assert not OUT.exists(), "Do not overwrite an existing v4"
    OUT.mkdir()
    (OUT / ".BUILDING").write_text("Rebuilt v4 is being checked.\n")
    (PLOT / "inputs/map_boundaries").mkdir(parents=True)
    shutil.copy2(
        TEMPLATE
        / "plots_v4_standalone/inputs/map_boundaries/ne_110m_admin_0_countries.geojson",
        PLOT / "inputs/map_boundaries/ne_110m_admin_0_countries.geojson",
    )
    stabilize_product_ids()
    old_station = {}
    new_station = {}
    indices = {}
    metadata = {}
    by_internal = {}
    copy_tasks = []
    product_rows = {}
    mask_arrays = {}
    source_dates = {}
    annual = []
    station_semantics = {}
    decisions = []
    for group in ["daily", "subdaily"]:
        rows = read(SRC / "stations" / group / "CAMELS-SPAT-SA-stations.csv")
        products = read(SRC / "timeseries" / group / "series_index.csv")
        old_station[group] = rows
        indices[group] = products
        by_internal[group] = {r["site_id"]: r for r in rows}
        metadata[group] = {
            m["source_station_key"]: m
            for r in rows
            for m in [js(r["main_metadata_json"])]
            + js(r["absorbed_station_metadata_json"])
        }
        product_rows[group] = []
        source_dates[group] = defaultdict(list)
        per_station = defaultdict(list)
        for x in products:
            station = by_internal[group][x["site_id"]]
            m = metadata[group][x["source_station_key"]]
            assert station["id"] == x["station_id"]
            stat, flow = product_type(x)
            basename = (
                unicodedata.normalize("NFKD", station["id"])
                .encode("ascii", "ignore")
                .decode()
                + "__"
                + x["series_id"]
            )
            base = OUT / group / "timeseries" / x["source"]
            base.mkdir(parents=True, exist_ok=True)
            qpath = base / (basename + ".csv.gz")
            mpath = base / (basename + ".valid_dates.npz")
            source = SRC / "timeseries" / group / x["path"]
            mask = SRC / "timeseries" / group / x["valid_dates_mask"]
            assert mask.is_file() and sha(mask) == x["mask_sha256"]
            with np.load(mask, allow_pickle=False) as z:
                d = z["valid_dates"].copy()
            assert len(d) == int(x["valid_measured_dates"]) and np.array_equal(
                d, np.unique(d)
            )
            mask_arrays[group, x["series_id"]] = d
            source_dates[group][x["source_station_key"]].append(d)
            copy_tasks.extend(
                [
                    (source, qpath, x["sha256"], int(x["bytes"])),
                    (mask, mpath, x["mask_sha256"], mask.stat().st_size),
                ]
            )
            j = js(x["definition_json"])
            rec = dict(
                product_id=x["series_id"],
                site_id=station["id"],
                source=x["source"],
                source_station_id=m["station_code"],
                source_role="main" if true(x["is_main_source"]) else "absorbed",
                selected_by_user=true(x.get("is_selected_review_product", "")),
                product_name=x["product"],
                aggregation=stat,
                flow_type=flow,
                unit="m3/s",
                valid_measured_days=len(d),
                row_count=int(x["rows"]),
                data_path=str(qpath.relative_to(OUT / group)),
                valid_dates_path=str(mpath.relative_to(OUT / group)),
                data_sha256=x["sha256"],
                valid_dates_sha256=x["mask_sha256"],
                original_filename=Path(x["source_path"]).name,
                source_url=j.get("source_url") or m.get("source_url", ""),
                nonnegative_only=true(j.get("nonnegative_discharge_only", False)),
                missing_values_json=packed(j.get("missing_values", [])),
                original_archive=j.get("source_archive", ""),
                original_archive_sha256=j.get("source_archive_sha256", ""),
                original_file_sha256=j.get("source_sha256", ""),
            )
            product_rows[group].append(rec)
            per_station[station["id"]].append(rec)
        new = []
        station_semantics[group] = []
        for r in rows:
            m = js(r["main_metadata_json"])
            absorbed = [
                compact_metadata(a) for a in js(r["absorbed_station_metadata_json"])
            ]
            primary = [x for x in per_station[r["id"]] if x["source_role"] == "main"]
            assert primary
            d = np.unique(
                np.concatenate(source_dates[group][r["main_source_station_key"]])
            )
            assert len(d) == int(r["valid_measurement_days"])
            choices = [x for x in primary if x["selected_by_user"]]
            assert len(choices) <= 1 and (
                choices[0]["product_id"] if choices else ""
            ) == r.get("review_selected_series_id", "")
            coord = []
            for c in js(r.get("coordinate_candidates_json")):
                mm = metadata[group].get(c["source_station_key"], {})
                coord.append(
                    dict(
                        source=mm.get("source", ""),
                        source_station_id=mm.get("station_code", ""),
                        latitude=number(c.get("latitude")),
                        longitude=number(c.get("longitude")),
                        reported_variants=c.get("coordinate_variants", []),
                        other_reported_positions=reported_positions(mm),
                    )
                )
            areas = []
            for a in js(r.get("area_candidates_json")):
                mm = metadata[group].get(a.get("source_station_key"), {})
                areas.append(
                    dict(
                        value=a["value"],
                        unit=a.get("unit", ""),
                        kind=a.get("kind", ""),
                        source=mm.get("source", ""),
                        source_station_id=mm.get("station_code", ""),
                        provider_field=a.get("field", ""),
                        reference=compact_ref(a.get("path", "")),
                    )
                )
            flag = true(
                r.get("coordinate_recovery_spatial_review_required", "")
            ) or true(r.get("location_review_required", ""))
            note = (
                "Coordinates from INAMEH-associated contributor catalogues; not independently verified against an official station inventory."
                if r["main_source"] == "HYDROSHARE_Venezuela"
                else (
                    "Published coordinate alternatives or source datum require outlet checking."
                    if flag
                    else ""
                )
            )
            row = dict(
                site_id=r["id"],
                name=r["station_name"],
                country=r["country"],
                latitude=number(r["latitude"]),
                longitude=number(r["longitude"]),
                main_source=r["main_source"],
                source_station_id=r["main_station_code"],
                reported_station_code=m.get("reported_station_code", ""),
                national_station_id=m.get("national_station_code", ""),
                identifier_type=m.get("source_identifier_type", ""),
                source_id_aliases="; ".join(js(m.get("ana_station_code_aliases_json"))),
                original_provider=original_provider(m),
                river=r.get("river", ""),
                elevation_m=number(r.get("elevation_m")),
                drainage_area_km2=number(r.get("drainage_area_km2")),
                station_type=r.get("station_type", ""),
                is_virtual_station=(
                    true(r.get("main_station_virtual", ""))
                    if r.get("main_station_physical_status_source", "").startswith(
                        "INA real="
                    )
                    else ""
                ),
                inventory_status=r.get("inventory_status", ""),
                has_data_in_2026=true(r.get("valid_data_in_2026", "")),
                timestep=group,
                start_date=r["first_valid_observation"],
                end_date=r["last_valid_observation"],
                start_year=int(r["first_valid_observation"][:4]),
                end_year=int(r["last_valid_observation"][:4]),
                valid_measured_days=len(d),
                effective_years=len(d) / 365.25,
                years_with_data=int(r["years_with_data"]),
                record_span_years=float(r["record_span_years"]),
                valid_coverage_pct=100 * float(r["coverage_fraction_of_record_span"]),
                valid_measured_days_from_1980=int(
                    r["valid_measurement_days_from_1980"]
                ),
                longest_internal_gap_days=int(r["longest_internal_gap_days"]),
                **{
                    k: int(r[k])
                    for k in [
                        "years_ge_10pct",
                        "years_ge_20pct",
                        "years_ge_80pct",
                        "years_ge_90pct",
                        "years_ge_95pct",
                        "years_100pct",
                        "longest_run_ge_90pct_years",
                    ]
                },
                aggregation_types="; ".join(
                    sorted({p["aggregation"] for p in primary})
                ),
                flow_types="; ".join(sorted({p["flow_type"] for p in primary})),
                product_count=len(primary),
                coordinate_datum=m.get("coordinate_datum", ""),
                coordinate_source=compact_ref(m.get("coordinate_source", "")),
                coordinate_reference_url=m.get("coordinate_metadata_url", ""),
                coordinate_check_needed=flag,
                coordinate_note=note,
                coordinate_alternatives_json=packed(coord),
                drainage_area_alternatives_json=packed(areas),
                absorbed_sources="; ".join(a["source"] for a in absorbed),
                absorbed_station_ids="; ".join(
                    a["source_station_id"] for a in absorbed
                ),
                absorbed_names="; ".join(a["name"] for a in absorbed),
                absorbed_latitudes="; ".join(str(a["latitude"]) for a in absorbed),
                absorbed_longitudes="; ".join(str(a["longitude"]) for a in absorbed),
                absorbed_drainage_areas_km2="; ".join(
                    str(a["drainage_area_km2"]) for a in absorbed
                ),
                absorbed_metadata_json=packed(absorbed),
            )
            new.append(row)
            years, counts = np.unique(
                d.astype("datetime64[D]").astype("datetime64[Y]").astype(int) + 1970,
                return_counts=True,
            )
            annual.extend(
                dict(
                    site_id=r["id"],
                    timestep=group,
                    country=r["country"],
                    year=int(y),
                    valid_measured_days=int(n),
                    effective_years=int(n) / 365.25,
                )
                for y, n in zip(years, counts)
            )
            members = sorted(
                (metadata[group][k]["source"], metadata[group][k]["station_code"])
                for k in js(r["confirmed_source_station_keys_json"])
            )
            station_semantics[group].append(
                [r["id"], r["main_source"], r["main_station_code"], members]
            )
        assert len(new) == len({r["site_id"] for r in new})
        new.sort(key=lambda r: (r["country"], r["site_id"]))
        new_station[group] = new
        write(OUT / group / "stations.csv", new)
        field_types(OUT / group / "stations.csv", new)
        write(OUT / group / "products.csv", product_rows[group])
        field_types(OUT / group / "products.csv", product_rows[group])
        # A compact availability copy lets the plotting folder travel independently.
        oldgis = read(
            SRC
            / "stations"
            / group
            / f"CAMELS-SPAT-SA-data-availability-QGIS_{group}.csv"
        )
        rename = {r["site_id"]: r["id"] for r in rows}
        plotrows = []
        keys = [
            "site_id",
            "name",
            "country",
            "latitude",
            "longitude",
            "main_source",
            "timestep",
            "record_start_date",
            "record_end_date",
            "start_year",
            "end_year",
            "years_with_data",
            "valid_measured_days",
            "effective_years",
            "post1980_valid_measured_days",
            "record_span_years",
            "valid_coverage_pct",
            "years_ge_10pct",
            "years_ge_20pct",
            "years_ge_80pct",
            "years_ge_90pct",
            "years_ge_95pct",
            "years_100pct",
            "longest_run_ge_90pct_years",
            "longest_internal_gap_days",
            "valid_days_2000_2019",
            "effective_years_2000_2019",
        ]
        for r in oldgis:
            z = {k: r[k] for k in keys}
            z["site_id"] = rename[r["site_id"]]
            plotrows.append(z)
        write(PLOT / "inputs" / group / "stations.csv", plotrows)
        olddec = read(
            SRC / "stations" / group / "audit/manual_review_pair_decisions.csv"
        )
        for r in olddec:
            a = metadata[group][r["left_source_station_key"]]
            b = metadata[group][r["right_source_station_key"]]
            mm = metadata[group].get(r.get("main_source_station_key"), {})
            decisions.append(
                dict(
                    timestep=group,
                    left=[a["source"], a["station_code"]],
                    right=[b["source"], b["station_code"]],
                    decision=r["decision"],
                    main=[mm.get("source", ""), mm.get("station_code", "")],
                )
            )
    write(PLOT / "inputs/annual_valid_measured_days.csv.gz", annual)
    print(
        "Prepared catalogues and", len(copy_tasks), "final data/mask files", flush=True
    )

    def copy_one(task):
        src, dst, expected, size = task
        assert src.stat().st_size == size and sha(src) == expected, src
        shutil.copy2(src, dst)
        assert dst.stat().st_ino != src.stat().st_ino
        assert dst.stat().st_size == size and sha(dst) == expected, dst

    with ThreadPoolExecutor(max_workers=4) as pool:
        futures = [pool.submit(copy_one, t) for t in copy_tasks]
        for n, f in enumerate(as_completed(futures), 1):
            f.result()
            if n % 4000 == 0 or n == len(futures):
                print("Verified copied files", n, "/", len(futures), flush=True)

    # Spatial identity remains exactly the already decided v3 identity.
    spatial = read(SRC / "delineation/CAMELS-SPAT-SA-stations-for-delineation.csv")
    cw = read(SRC / "delineation/v3-to-delineation-crosswalk.csv")
    linked = defaultdict(list)
    newcross = []
    for r in cw:
        g = r["dataset_option"]
        station = by_internal[g][r["v3_site_id"]]
        linked[r["delineation_site_id"]].append((g, station))
        newcross.append(
            dict(
                timestep=g,
                site_id=station["id"],
                delineation_site_id=r["delineation_site_id"],
                metadata_selected=true(r["metadata_row_retained"]),
            )
        )
    basicfields = [
        "site_id",
        "latitude",
        "longitude",
        "name",
        "country",
        "main_source",
        "drainage_area_km2",
    ]
    basics = []
    extras = []
    outlet_avail = []
    outlet_products = defaultdict(list)
    fullmap = {r["site_id"]: r for r in spatial}
    crossmap = {
        (r["dataset_option"], r["v3_site_id"]): r["delineation_site_id"] for r in cw
    }
    for g, items in indices.items():
        for p in items:
            oid = crossmap[g, p["site_id"]]
            if p["source_station_key"] == fullmap[oid]["main_source_station_key"]:
                outlet_products[oid].append(mask_arrays[g, p["series_id"]])
    for r in spatial:
        basics.append({k: r[k] for k in basicfields})
        members = []
        ids = {}
        for g, station in linked[r["site_id"]]:
            ids[g] = station["id"]
            for m in [js(station["main_metadata_json"])] + js(
                station["absorbed_station_metadata_json"]
            ):
                members.append(
                    dict(
                        timestep=g,
                        is_main_source=m["source_station_key"]
                        == station["main_source_station_key"],
                        **compact_metadata(m),
                    )
                )
        extras.append(
            dict(
                **{k: r[k] for k in basicfields},
                source_station_id=r["original_station_code"],
                metadata_timestep=r["main_metadata_dataset"],
                daily_station_id=ids.get("daily", ""),
                subdaily_station_id=ids.get("subdaily", ""),
                has_daily="daily" in ids,
                has_subdaily="subdaily" in ids,
                coordinate_datum=r.get("coordinate_datum", ""),
                coordinate_source=compact_ref(r.get("coordinate_source", "")),
                coordinate_check_needed=true(
                    r.get("coordinate_recovery_spatial_review_required", "")
                ),
                all_source_metadata_json=packed(members),
            )
        )
        days = np.unique(np.concatenate(outlet_products[r["site_id"]]))
        counts = {}
        for start, end in [(1980, 2019), (1990, 2019), (2000, 2019)]:
            n = int(
                (
                    (days >= int(np.datetime64(f"{start}-01-01").astype(int)))
                    & (days < int(np.datetime64(f"{end+1}-01-01").astype(int)))
                ).sum()
            )
            counts[f"valid_days_{start}_{end}"] = n
            counts[f"effective_years_{start}_{end}"] = n / 365.25
        outlet_avail.append(dict(**{k: r[k] for k in basicfields}, **counts))
    write(OUT / "delineation/stations.csv", basics)
    field_types(OUT / "delineation/stations.csv", basics)
    write(OUT / "delineation/station_metadata.csv", extras)
    field_types(OUT / "delineation/station_metadata.csv", extras)
    write(OUT / "delineation/station_crosswalk.csv", newcross)
    write(OUT / "delineation/data_availability.csv", outlet_avail)
    field_types(OUT / "delineation/data_availability.csv", outlet_avail)
    write(PLOT / "inputs/delineation/data_availability.csv", outlet_avail)
    selections = {}
    for key, minimum in [
        ("1980_2019_at_least_20", 7305),
        ("1990_2019_more_than_20", 7306),
    ]:
        period = "1980_2019" if key.startswith("1980") else "1990_2019"
        rows = [
            {k: r[k] for k in basicfields}
            for r in outlet_avail
            if r["valid_days_" + period] >= minimum
        ]

        path = OUT / "delineation" / ("stations_" + key + ".csv")
        write(path, rows)
        field_types(path, rows)
        selections[key] = len(rows)
    counts = defaultdict(dict)
    for g, rows in new_station.items():
        for c, n in Counter(r["country"] for r in rows).items():
            counts[c][g] = n
    for c, n in Counter(r["country"] for r in basics).items():
        counts[c]["unique_outlets"] = n
    write(
        OUT / "station_counts.csv",
        [
            dict(
                country=c,
                daily=v.get("daily", 0),
                subdaily=v.get("subdaily", 0),
                unique_outlets=v.get("unique_outlets", 0),
            )
            for c, v in sorted(counts.items())
        ],
    )
    state = dict(
        version="v4",
        release_date="2026-12-07",
        source_assessment_date="2026-12-03",
        source_release_manifest_sha256=sha(PACKAGE / "INPUT_MANIFEST.csv"),
        counts={
            **{g: len(r) for g, r in new_station.items()},
            "unique_outlets": len(basics),
        },
        station_columns={g: len(rows[0]) for g, rows in new_station.items()},
        source_membership_fingerprints={
            g: fingerprint(rows) for g, rows in station_semantics.items()
        },
        manual_decisions=decisions,
        selected_products={
            g: sorted(
                [r["site_id"], r["product_id"]] for r in rows if r["selected_by_user"]
            )
            for g, rows in product_rows.items()
        },
        products={g: len(rows) for g, rows in product_rows.items()},
        selection_counts=selections,
        rebuilt_from_source_observations=True,
        basic_outlet_semantic_sha256=fingerprint(
            [[r[k] for k in basicfields] for r in basics]
        ),
    )
    (SRC / "rebuilt_release_state.json").write_text(
        json.dumps(state, indent=2, ensure_ascii=False) + "\n"
    )
    finish_release(state)
    print(
        json.dumps(
            {
                k: v
                for k, v in state.items()
                if k not in ["manual_decisions", "selected_products"]
            },
            indent=2,
        ),
        flush=True,
    )


def stabilize_product_ids():
    """Keep stable public product IDs while cache/workspace paths can change."""

    def signature(r, j):
        return (
            r["source_station_key"],
            r["product"],
            j["date_column"],
            j["value_column"],
            Path(r["source_path"]).name,
        )

    with gzip.open(SUPPORT / "product_identifiers.csv.gz", "rt") as f:
        registry = list(csv.DictReader(f))
    for group in ["daily", "subdaily"]:
        known = {
            (
                r["source_station_key"],
                r["product"],
                r["date_column"],
                r["value_column"],
                r["original_filename"],
            ): r["product_id"]
            for r in registry
            if r["timestep"] == group
        }
        assert len(known) == sum(r["timestep"] == group for r in registry)
        path = SRC / "timeseries" / group / "series_index.csv"
        rows = read(path)
        renames = {}
        for r in rows:
            sig = signature(r, js(r["definition_json"]))
            renames[r["series_id"]] = known.get(
                sig, hashlib.sha256(packed([group, *sig]).encode()).hexdigest()[:24]
            )
        assert len(set(renames.values())) == len(renames)
        for r in rows:
            r["series_id"] = renames[r["series_id"]]
            if r.get("selected_review_series_id"):
                r["selected_review_series_id"] = renames[r["selected_review_series_id"]]
        write(path, rows)
        path = SRC / "stations" / group / "CAMELS-SPAT-SA-stations.csv"
        stations = read(path)
        for r in stations:
            if r.get("review_selected_series_id"):
                r["review_selected_series_id"] = renames[r["review_selected_series_id"]]
        write(path, stations)


def make_manifest(root):
    items = []
    for p in sorted(root.rglob("*")):
        if (
            not p.is_file()
            or str(p.relative_to(root)) in {"MANIFEST.csv", "validation_report.json"}
            or p.name in {".BUILDING", ".DS_Store"}
            or "__pycache__" in p.parts
        ):
            continue
        items.append(
            dict(path=str(p.relative_to(root)), bytes=p.stat().st_size, sha256=sha(p))
        )
    write(root / "MANIFEST.csv", items)


def finish_release(state):
    """Install final documentation/plotting code and check scientific equivalence."""
    expected = json.loads((SUPPORT / "expected_release.json").read_text())
    for field in [
        "counts",
        "source_membership_fingerprints",
        "manual_decisions",
        "selected_products",
        "products",
        "selection_counts",
        "basic_outlet_semantic_sha256",
    ]:
        # Decisions are compared by identity and choice, independent of CSV order.
        left = state[field]
        right = expected[field]
        if field == "manual_decisions":
            left = sorted(map(packed, left))
            right = sorted(map(packed, right))
        assert left == right, (
            "Rebuild differs from decided v4",
            field,
            left if field not in {"manual_decisions"} else "",
        )
    for name in [
        "README.md",
        "index.html",
        "data_dictionary.csv",
        "requirements.txt",
        "validate_release.py",
        "provider_summary.csv",
        "CAMELS-SPAT-SA-v4-filtering-and-duplicate-rules.docx",
    ]:
        shutil.copy2(TEMPLATE / name, OUT / name)
    # Exported releases carry their own relative-path configuration. They can
    # rebuild without importing the code repository or the archived v4.
    from config import RAW_ROOT
    portable_settings = {
        "project_root": os.path.relpath(PROJECT, OUT),
        "raw_root": os.path.relpath(RAW_ROOT, OUT),
        "workspace": os.path.relpath(OUT.with_name(OUT.name + "_work"), OUT),
        "release": os.path.relpath(OUT.with_name(OUT.name + "_rebuilt"), OUT),
        "metadata_root": os.path.relpath(OUT.with_name(OUT.name + "_metadata"), OUT),
        "workers": int(os.environ.get("CAMELS_WORKERS", "2")),
    }
    (OUT / "discharge_build_config.json").write_text(json.dumps(portable_settings, indent=2) + "\n")
    release_readme = OUT / "README.md"
    title, body = release_readme.read_text(encoding="utf-8").split("\n", 1)
    release_readme.write_text(
        title + "\n\n> Rebuilt by the South America discharge workflow in camels_spat_sa. "
        "The actual default paths are recorded in `discharge_build_config.json`; "
        "they override the historical path table below. Run `python rebuild/rebuild.py --check` "
        "to check this exported copy.\n" + body,
        encoding="utf-8",
    )
    for name in [
        "README.md",
        "requirements.txt",
        "plot_data_availability.py",
        "plot_data_availability.ipynb",
    ]:
        shutil.copy2(TEMPLATE / "plots_v4_standalone" / name, PLOT / name)
    provenance = json.loads(
        (TEMPLATE / "plots_v4_standalone/input_provenance.json").read_text()
    )
    for r in provenance["input_files"]:
        p = PLOT / r["copy"]
        r.update(bytes=p.stat().st_size, sha256=sha(p))
    (PLOT / "input_provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    shutil.copytree(
        PACKAGE,
        OUT / "rebuild",
        ignore=shutil.ignore_patterns("__pycache__", ".DS_Store"),
    )
    subprocess.run(
        [sys.executable, str(PLOT / "plot_data_availability.py")], check=True
    )
    (OUT / "validation_report.json").write_text(json.dumps({"passed": False, "validation": "pending"}) + "\n")
    make_manifest(OUT)
    subprocess.run([sys.executable, str(OUT / "validate_release.py")], check=True)
    (OUT / ".BUILDING").unlink()


if __name__ == "__main__":
    main()
