#!/usr/bin/env python3
"""Package source products separately by timestep without merging providers.

Declared products reuse the preserved normalized CSV snapshots after source-byte
verification. Mixed-cadence products are split by the assessed date masks, without
averaging or changing clocks. Quality flags and missing-value rows are retained;
availability uses only the quality-screened dates in the accompanying mask.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from config import PACKAGE, SUPPORT, WORK, PROJECT_ROOT, RAW_ROOT

from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
import argparse, csv, gzip, hashlib, json, os, shutil, sys, threading, io
import numpy as np
import pandas as pd

PROJECT = PROJECT_ROOT
V2 = WORK
SNAPSHOT = V2 / "inputs/source_snapshot"
ROOT = RAW_ROOT
sys.path.insert(0, str(PACKAGE / "src"))
from release_paths import project_path
from availability_by_timestep import Reader, savecsv, savejson, jt, digest

csv.field_size_limit(50000000)


def read(p):
    with p.open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def build(workers, groups=("daily", "subdaily")):
    reader = Reader()
    nc_cache = {}
    nc_lock = threading.Lock()
    tasks = []
    for group in groups:
        for station in read(V2 / "stations" / group / "CAMELS-SPAT-SA-stations.csv"):
            main = station["main_source_station_key"]
            assert main.startswith("local_datasets|")
            for product in json.loads(station["all_source_products_json"]):
                key = product["source_station_key"]
                assert (
                    key.startswith("local_datasets|")
                    and not product["source"].startswith("CAMELS")
                    and product["source"] != "GRDC"
                )
                j = product["definition"]
                identifier = hashlib.sha256(jt([key, j, group]).encode()).hexdigest()[
                    :24
                ]
                tasks.append((group, station, product, identifier))

    def one(task):
        group, station, product, sid = task
        j = product["definition"]
        key = product["source_station_key"]
        provider = product["source"]
        base = V2 / "timeseries" / group
        out = base / provider / (sid + ".csv.gz")
        head = out.with_suffix(".json")
        out.parent.mkdir(exist_ok=True, parents=True)
        record = dict(
            series_id=sid,
            timestep=group,
            dataset_option=group,
            site_id=station["candidate_id"],
            station_id=station.get("id", ""),
            source_station_key=key,
            source=provider,
            is_main_source=key == station["main_source_station_key"],
            is_selected_review_product=sid
            == station.get("review_selected_series_id", ""),
            selected_review_series_id=station.get("review_selected_series_id", ""),
            manual_review_applied=str(station.get("manual_review_applied", "")).lower()
            == "true",
            product=j["product"],
            original_grain=j.get("original_grain", j["grain"]),
            valid_measured_dates=j["assigned_valid_measurement_days"],
            source_path=j["path"],
            path=str(out.relative_to(base)),
            quality_flags_retained=True,
            source_clock_preserved=True,
            definition=j,
        )
        if out.exists() and head.exists():
            old = json.loads(head.read_text())
            if old.get("definition") == j and old.get("sha256") == digest(out):
                # Observations are reusable; station-group/main links must follow
                # this dataset's current independently deduplicated catalogue.
                refreshed = dict(old, **record)
                refreshed.update(
                    main_source=station["main_source"],
                    station_name=station["station_name"],
                    country=station["country"],
                    latitude=station["latitude"],
                    longitude=station["longitude"],
                    drainage_area_km2=station["drainage_area_km2"],
                )
                if refreshed != old:
                    savejson(head, refreshed)
                return refreshed
        meta = json.loads(
            (project_path(j["date_group_cache"])).with_suffix(".json").read_text()
        )
        p = project_path(meta["observation_path"])
        dc = meta["date_column"]
        vc = meta["value_column"]
        ex = reader.exports.get(
            (
                key,
                j["path"],
                j["product"],
                j.get("original_grain", j["grain"]),
                j["value_column"],
            )
        )
        with np.load(project_path(j["date_group_cache"]), allow_pickle=False) as z:
            valid = z[group]
        mask = base / provider / (sid + ".valid_dates.npz")
        with mask.open("wb") as f:
            np.savez_compressed(f, valid_dates=valid)
        record["valid_dates_mask"] = str(mask.relative_to(base))
        record["mask_sha256"] = digest(mask)
        tmp = out.with_suffix(".part")
        native = bool(j.get("native_cadence_classified"))
        method = ""
        if (
            not native
            and ex
            and (meta["storage_fallback_to_normalized_copy"] or reader.same_snapshot(p))
        ):
            existing = SNAPSHOT / "normalized_timeseries" / ex["path"]
            shutil.copy2(existing, tmp)
            method = "Preserved normalized declared-timestep product; quality flags and missing rows retained"
            record.update(rows=int(ex["rows"]), numeric_rows=int(ex["numeric_rows"]))
        elif not native and provider == "HIDROWEB" and p.name.endswith(".csv.gz"):
            # These prepared ANA products contain scalar code/time/Q/row-index
            # fields, so stream their existing rows instead of parsing millions
            # of observations again just to change two column labels.
            rows = 0
            last_byte = b"\n"
            with gzip.open(p, "rb") as source, gzip.open(
                tmp, "wb", compresslevel=1
            ) as target:
                columns = next(csv.reader([source.readline().decode("utf-8-sig")]))
                assert dc in columns and vc in columns
                assert set(columns) <= {
                    "station_code",
                    dc,
                    vc,
                    "source_row",
                    "consistency_level",
                    "value_status",
                    "daily_mean_flag",
                    "discharge_method",
                    "source_month",
                }, "Unexpected nonscalar Hidroweb fields; use the generic CSV exporter"
                header = io.StringIO()
                csv.writer(header, lineterminator="\n").writerow(
                    [
                        "timestamp" if c == dc else "discharge_m3_s" if c == vc else c
                        for c in columns
                    ]
                )
                target.write(header.getvalue().encode("utf-8"))
                while True:
                    block = source.read(1024 * 1024)
                    if not block:
                        break
                    target.write(block)
                    rows += block.count(b"\n")
                    last_byte = block[-1:]
                if last_byte != b"\n":
                    rows += 1
            record.update(
                rows=rows,
                numeric_rows=None,
                numeric_rows_count_status="Not recounted during streaming copy; quality-screened measured dates were assessed independently",
            )
            method = "Actual prepared ANA scalar records streamed unchanged; timestamp and discharge column labels standardized; quality date mask remains separate"
        elif j.get("format") == "NetCDF":
            from netCDF4 import Dataset, num2date

            cache_key = (str(p), j["date_column"], j["value_column"])
            with nc_lock:
                if cache_key not in nc_cache:
                    with Dataset(p) as ds:
                        tv = ds.variables[j["date_column"]]
                        times = num2date(
                            tv[:],
                            tv.units,
                            calendar=getattr(tv, "calendar", "standard"),
                            only_use_cftime_datetimes=False,
                            only_use_python_datetimes=True,
                        )
                        ds_dates = np.array([t.strftime("%Y-%m-%d") for t in times])
                        ids = np.asarray(ds.variables[j["station_dimension"]][:])
                        values = np.ma.filled(
                            ds.variables[j["value_column"]][:], np.nan
                        )
                    nc_cache[cache_key] = (ds_dates, ids, values, digest(p))
                ds_dates, ids, values, source_hash = nc_cache[cache_key]
            ix = np.flatnonzero(ids == j["station_coordinate"])
            assert len(ix) == 1
            q = np.asarray(values[:, int(ix[0])], dtype=float)
            keep = np.isin(
                ds_dates.astype("datetime64[D]").astype("int32"), valid
            ) & np.isfinite(q)
            for fill in j.get("missing_values", []):
                keep &= q != float(fill)
            assert int(keep.sum()) == len(valid)
            frame = pd.DataFrame(dict(timestamp=ds_dates[keep], discharge_m3_s=q[keep]))
            with gzip.open(
                tmp, "wt", encoding="utf-8", newline="", compresslevel=1
            ) as stream:
                frame.to_csv(stream, index=False)
            record.update(
                rows=len(frame), numeric_rows=len(frame), source_sha256=source_hash
            )
            method = "Fresh downloaded NetCDF station slice at assessed valid dates; no previous normalized file assumed equivalent"
        else:
            rows = numeric = 0
            with gzip.open(
                tmp, "wt", encoding="utf-8", newline="", compresslevel=1
            ) as stream:
                wrote = False
                for f in pd.read_csv(
                    p, dtype=str, keep_default_na=False, chunksize=200000
                ):
                    text = f[dc].str.replace(
                        r"(?:Z|[+-]\d{2}:?\d{2})\s*$", "", regex=True
                    )
                    d = pd.to_datetime(
                        text.str[:10], format="ISO8601", errors="coerce"
                    ).to_numpy(dtype="datetime64[D]")
                    f = f.loc[np.isin(d.astype("int32"), valid)].copy()
                    if f.empty:
                        continue
                    # Keep source timestamp text; only change the column labels.
                    f = f.rename(columns={dc: "timestamp", vc: "discharge_m3_s"})
                    front = ["timestamp", "discharge_m3_s"]
                    f = f[front + [c for c in f if c not in front]]
                    f.to_csv(stream, index=False, header=not wrote)
                    wrote = True
                    rows += len(f)
                    numeric += int(
                        pd.to_numeric(f["discharge_m3_s"], errors="coerce")
                        .notna()
                        .sum()
                    )
                if not wrote:
                    raise RuntimeError("No observations in assigned date mask: " + key)
            record.update(rows=rows, numeric_rows=numeric)
            method = "Actual source observations restricted to assigned timestep dates; no resampling; quality flags retained"
        tmp.replace(out)
        record.update(
            export_method=method,
            sha256=digest(out),
            bytes=out.stat().st_size,
            status="exported",
            main_source=station["main_source"],
            station_name=station["station_name"],
            country=station["country"],
            latitude=station["latitude"],
            longitude=station["longitude"],
            drainage_area_km2=station["drainage_area_km2"],
        )
        from value_samples import verify_export

        record["original_value_samples_checked"] = verify_export(group, key, j, out)
        savejson(head, record)
        return record

    results = []
    errors = []
    with ThreadPoolExecutor(max_workers=workers) as ex:
        jobs = {ex.submit(one, t): t[3] for t in tasks}
        for n, f in enumerate(as_completed(jobs), 1):
            try:
                results.append(f.result())
            except Exception as e:
                errors.append(dict(series_id=jobs[f], error=f"{type(e).__name__}: {e}"))
            if n % 250 == 0 or n == len(tasks):
                status = dict(
                    done=n,
                    planned=len(tasks),
                    exported=len(results),
                    errors=len(errors),
                )
                savejson(V2 / "audit/timeseries_export_progress.json", status)
                savejson(V2 / "audit/timeseries_export_errors.json", errors)
                print(status, flush=True)
    for group in groups:
        records = [r for r in results if r["timestep"] == group]
        savecsv(
            V2 / "timeseries" / group / "series_index.csv",
            [
                dict(
                    {k: v for k, v in r.items() if k != "definition"},
                    definition_json=jt(r["definition"]),
                )
                for r in sorted(records, key=lambda r: r["series_id"])
            ],
        )
    savejson(V2 / "audit/timeseries_export_errors.json", errors)
    if errors:
        raise RuntimeError(str(len(errors)) + " export errors; see audit")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workers", type=int, default=4)
    p.add_argument(
        "--groups",
        nargs="+",
        choices=["daily", "subdaily"],
        default=["daily", "subdaily"],
    )
    a = p.parse_args()
    build(a.workers, a.groups)
