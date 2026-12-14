"""Assess actual quality-screened dates separately for daily and subdaily records.

Input inventories retain their full source metadata. Existing observations are
reused only from verified source copies; new downloads are additional products,
never a replacement for the preserved provider snapshots. Native cadence can
change by month, and occasional measurements remain a separate category.
"""

import os
from config import PACKAGE, SUPPORT, WORK, PROJECT_ROOT, RAW_ROOT


from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
from collections import defaultdict, Counter
import calendar, csv, datetime as dt, gzip, hashlib, io, json, math, os, re, sys, threading
import numpy as np
import pandas as pd
from source_scope import allowed, assert_allowed, VERSION as SOURCE_SCOPE_VERSION
from ina_product_policy import (
    select as select_ina_products,
    VERSION as INA_POLICY_VERSION,
)

PROJECT = PROJECT_ROOT
V2 = WORK
SNAPSHOT = V2 / "inputs/source_snapshot"
ROOT = RAW_ROOT
ASOF = "2026-12-03"
LEGACY_OBSERVATION_CUTOFF = "2026-11-26"
CACHE = V2 / "work/date_cache"
GROUPS = ["daily", "subdaily", "occasional"]
FLAGS = {
    "is_valid_numeric_q",
    "quality_flag",
    "libelle_qualification",
    "libelle_qualification_obs",
    "before_station_start_source",
    "before_station_start_month_source",
}
csv.field_size_limit(50_000_000)


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for b in iter(lambda: f.read(1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def jt(x):
    return json.dumps(x, sort_keys=True, ensure_ascii=False, separators=(",", ":"))


def union(items):
    items = [np.asarray(x, dtype="int32") for x in items if len(x)]
    return np.unique(np.concatenate(items)) if items else np.array([], dtype="int32")


def savejson(path, x):
    path.parent.mkdir(parents=True, exist_ok=True)
    t = path.with_suffix(path.suffix + ".part")
    t.write_text(json.dumps(x, indent=2, ensure_ascii=False))
    t.replace(path)


def savecsv(path, rows, fields=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = fields or list(dict.fromkeys(k for r in rows for k in r))
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "wt", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def classify_days(stamps, sporadic=False):
    # Same auditable monthly cadence rule used in the preceding release.
    day = stamps // 86_400_000_000_000
    dates, counts = np.unique(day, return_counts=True)
    months = dates.astype("datetime64[D]").astype("datetime64[M]")
    labels = np.full(len(dates), "occasional", dtype="<U10")
    for month in np.unique(months):
        pos = np.flatnonzero(months == month)
        d = dates[pos]
        c = counts[pos]
        multiple = c >= 2
        consecutive = float(np.mean(np.diff(d) == 1)) if len(d) > 1 else 0
        if sporadic:
            continue
        if len(pos) >= 7 and multiple.sum() >= 3 and multiple.mean() >= 0.5:
            labels[pos] = "subdaily"
        else:
            labels[pos[multiple]] = "subdaily"
            if len(pos) >= 7 and consecutive >= 0.5:
                labels[pos[~multiple]] = "daily"
    return {g: dates[labels == g].astype("int32") for g in GROUPS}


def native(row, j):
    return (
        j["grain"] == "irregular"
        or bool(j.get("classify_native"))
        or (row["source"] == "SENAMHI_PERU" and "hourly_snapshot" in j["product"])
    )


class Reader:
    def __init__(self):
        self.expected = {}
        self.original_sizes = {}
        self.verified = {}
        self.lock = threading.Lock()
        self.old_dates = {}
        self.exports = {}
        self.errors = []
        self.nc_dates = {}
        self.nc_values = {}
        self.recoveries = json.loads(
            (SUPPORT / "observation_recoveries.json").read_text()
        )

    def same_snapshot(self, path):
        return False

    def location(self, row, j):
        path = ROOT / j["path"]
        if path.is_file() and path.stat().st_size:
            return path, j["date_column"], j["value_column"], None, False
        for item in self.recoveries:
            if (
                item["source_station_key"] == row["source_station_key"]
                and item["original_path"] == j["path"]
                and item["product"] == j["product"]
            ):
                p = PACKAGE / item["file"]
                assert digest(p) == item["sha256"]
                return (
                    p,
                    item["date_column"],
                    item["value_column"],
                    None,
                    item["normalized"],
                )
        return path, j["date_column"], j["value_column"], None, False

    def cache_key(self, row, j, path):
        st = path.stat()
        state = dict(
            schema="separate_timestep_dates_v2",
            source=row["source_station_key"],
            job=j,
            path=os.path.relpath(path, PROJECT),
            bytes=st.st_size,
            mtime_ns=st.st_mtime_ns,
            asof=j.get("assessment_cutoff", LEGACY_OBSERVATION_CUTOFF),
            cadence="observed_cadence_month_v1",
            code_sha256="3a565fc8e9c040daf5b614824b770e30b7d2e84ee9046010010b8da4faf55097",  # Observation parser version; stats-only edits retain date caches.
        )
        return hashlib.sha256(jt(state).encode()).hexdigest(), state

    def product(self, row, j):
        path, dc, vc, entry, fallback = self.location(row, j)
        if not path.is_file() or not path.stat().st_size:
            return None, dict(
                status="missing_or_empty_observation_copy", source_path=j["path"]
            )
        key, state = self.cache_key(row, j, path)
        target = CACHE / (key + ".npz")
        metadata = target.with_suffix(".json")
        if target.is_file() and metadata.is_file():
            with np.load(target, allow_pickle=False) as z:
                groups = {g: z[g] for g in GROUPS}
            return groups, json.loads(metadata.read_text())
        is_native = native(row, j)
        basis = "Actual source observations"
        rows = quality_excluded = 0
        k = (
            row["source_station_key"],
            j["path"],
            j["product"],
            j["grain"],
            j["value_column"],
        )
        old = self.old_dates.get(k)
        # A byte-verified original snapshot and an unchanged normalized cache let us
        # reuse exact dates; the actual data interval must precede its original cutoff.
        if (
            not is_native
            and old
            and not fallback
            and self.same_snapshot(path)
            and row.get("last_observation", "") <= old[1].get("asof", "")
        ):
            oldpath, m = old
            export = SNAPSHOT / "normalized_timeseries" / self.exports[k]["path"]
            st = export.stat()
            if (
                st.st_size == m["bytes"]
                and st.st_mtime_ns == m["mtime_ns"]
                and m["job"] == j
            ):
                with np.load(oldpath, allow_pickle=False) as z:
                    days = z["valid"].astype("int32")
                    numeric_count = len(z["numeric"])
                groups = {
                    g: days if g == j["grain"] else np.array([], dtype="int32")
                    for g in GROUPS
                }
                basis = "Exact existing date cache: original source SHA256 and normalized-file fingerprint verified"
                rows = int(m["numeric_rows"])
            else:
                groups = None
        else:
            groups = None
        if groups is None:
            numeric = []
            validparts = []
            stamps = []
            if j.get("format") == "NetCDF" and not fallback:
                # Read a single station slice, never a full global discharge cube.
                from netCDF4 import Dataset, num2date

                with self.lock:
                    with Dataset(path) as ds:
                        ids = np.asarray(ds.variables[j["station_dimension"]][:])
                        idx = np.flatnonzero(ids == j["station_coordinate"])
                        assert len(idx) == 1
                        date_key = (str(path), j["date_column"])
                        if date_key not in self.nc_dates:
                            tv = ds.variables[j["date_column"]]
                            d = num2date(
                                tv[:],
                                tv.units,
                                calendar=getattr(tv, "calendar", "standard"),
                                only_use_cftime_datetimes=False,
                                only_use_python_datetimes=True,
                            )
                            self.nc_dates[date_key] = np.array(
                                [x.strftime("%Y-%m-%d") for x in d],
                                dtype="datetime64[D]",
                            )
                        dates = self.nc_dates[date_key]
                        value_key = (str(path), j["value_column"])
                        if value_key not in self.nc_values:
                            self.nc_values[value_key] = np.ma.filled(
                                ds.variables[j["value_column"]][:], np.nan
                            )
                        q = self.nc_values[value_key][:, int(idx[0])]
                good = (
                    np.isfinite(q)
                    & ~np.isnat(dates)
                    & (dates >= np.datetime64("1800-01-01"))
                    & (
                        dates
                        <= np.datetime64(
                            j.get("assessment_cutoff", LEGACY_OBSERVATION_CUTOFF)
                        )
                    )
                )
                for fill in j.get("missing_values", []):
                    good &= q != float(fill)
                days = np.unique(dates[good].astype("int32"))
                groups = {
                    g: days if g == "daily" else np.array([], dtype="int32")
                    for g in GROUPS
                }
                numeric_count = len(days)
                rows = int(good.sum())
            else:
                for f in pd.read_csv(
                    path,
                    dtype=str,
                    keep_default_na=False,
                    usecols=lambda c: c in {dc, vc} | FLAGS,
                    chunksize=200000,
                ):
                    rows += len(f)
                    text = f[dc].str.replace(
                        r"(?:Z|[+-]\d{2}:?\d{2})\s*$", "", regex=True
                    )
                    dates = pd.to_datetime(
                        text.str[:10], format="ISO8601", errors="coerce"
                    ).to_numpy(dtype="datetime64[D]")
                    q = pd.to_numeric(f[vc], errors="coerce").to_numpy(float)
                    good = (
                        np.isfinite(q)
                        & ~np.isnat(dates)
                        & (dates >= np.datetime64("1800-01-01"))
                        & (
                            dates
                            <= np.datetime64(
                                j.get("assessment_cutoff", LEGACY_OBSERVATION_CUTOFF)
                            )
                        )
                    )
                    for fill in j.get("missing_values", []):
                        good &= q != float(fill)
                    if j.get("nonnegative_discharge_only"):
                        good &= q >= 0
                    numeric.append(np.unique(dates[good].astype("int32")))
                    before = good.copy()
                    for flag in FLAGS & set(f):
                        if flag == "is_valid_numeric_q":
                            good &= f[flag].str.lower().eq("true").to_numpy()
                        elif flag.startswith("before_"):
                            good &= ~f[flag].str.lower().eq("true").to_numpy()
                        else:
                            good &= (
                                ~f[flag]
                                .str.lower()
                                .str.contains(
                                    "invalide|invalid|rechazad|incorrect|mauvaise",
                                    regex=True,
                                )
                                .to_numpy()
                            )
                    quality_excluded += int((before & ~good).sum())
                    validparts.append(np.unique(dates[good].astype("int32")))
                    if is_native:
                        t = pd.to_datetime(
                            text, format="ISO8601", errors="coerce"
                        ).to_numpy(dtype="datetime64[ns]")
                        stamps.append(t[good & ~np.isnat(t)].astype("int64"))
                numeric_count = len(union(numeric))
                valid = union(validparts)
                if is_native:
                    times = (
                        np.unique(np.concatenate(stamps))
                        if stamps
                        else np.array([], dtype="int64")
                    )
                    groups = classify_days(
                        times,
                        row["source"] == "INA" and j["product"].startswith("var_29_"),
                    )
                    assert np.array_equal(union(list(groups.values())), valid)
                else:
                    groups = {
                        g: valid if g == j["grain"] else np.array([], dtype="int32")
                        for g in GROUPS
                    }
        meta = dict(
            status="assessed",
            source_station_key=row["source_station_key"],
            definition=j,
            observation_path=os.path.relpath(path, PROJECT),
            date_column=dc,
            value_column=vc,
            storage_fallback_to_normalized_copy=fallback,
            native_cadence_classified=is_native,
            basis=basis,
            numeric_dates=numeric_count,
            rows_read_or_original_numeric_rows=rows,
            explicit_quality_excluded_rows=quality_excluded,
            group_valid_days={g: len(v) for g, v in groups.items()},
            state=state,
        )
        temporary = target.with_suffix(".tmp")
        with temporary.open("wb") as f:
            np.savez_compressed(f, **groups)
        temporary.replace(target)
        savejson(metadata, meta)
        return groups, meta


def load_sources():
    rows = {}
    for group in ["local_datasets"]:
        with gzip.open(
            SUPPORT / "provider_inventory.csv.gz", "rt", encoding="utf-8-sig"
        ) as f:
            for r in csv.DictReader(f):
                r["dataset_group"] = group
                r["source_station_key"] = group + "|" + r["station_id"]
                assert_allowed(r)
                r["_base_jobs"] = [
                    j
                    for j in json.loads(r["series_definitions_json"])
                    if j["grain"] in ["daily", "subdaily", "irregular"]
                ]
                r["_new_jobs"] = []
                rows[r["source_station_key"]] = r
    lookup = {(r["source"], r["station_code"]): r for r in rows.values()}

    def add(
        source, code, path, product, grain, dc="datetime_source", native_mode=False
    ):
        r = lookup.get((source, code))
        if r is None:
            # All source inventories are preserved; report new unmapped station IDs rather
            # than borrowing coordinates from a different provider.
            key = f"local_datasets|{source}:station:{code}"
            r = dict(
                source_station_key=key,
                station_id=f"{source}:station:{code}",
                source=source,
                station_code=code,
                national_station_code=code,
                station_name="",
                country={
                    "DGA": "Chile",
                    "IDEAM": "Colombia",
                    "INA": "Argentina",
                    "SENAMHI_PERU": "Peru",
                    "CVC": "Colombia",
                    "HIDROWEB": "Brazil",
                    "HYDROPORTAIL_FRENCH_GUIANA": "French Guiana",
                }.get(source, ""),
                latitude="",
                longitude="",
                drainage_area_km2="",
                river="",
                dataset_group="local_datasets",
                assessment_date=ASOF,
                _base_jobs=[],
                _new_jobs=[],
            )
            if source == "DGA":
                p = ROOT / "DGA/logs/subdaily_2026-11-26" / f"{code}.json"
                if p.exists():
                    m = json.loads(p.read_text())
                    r.update(
                        station_name=m.get("station_name", ""),
                        latitude=m.get("latitude", ""),
                        longitude=m.get("longitude", ""),
                        inventory_update_metadata_json=jt(
                            m.get("station_metadata", {})
                        ),
                    )
            rows[key] = r
            lookup[source, code] = r
        r["_new_jobs"].append(
            dict(
                path=str(path.relative_to(ROOT)),
                product=product,
                grain=grain,
                date_column=dc,
                value_column="discharge_m3_s",
                classify_native=native_mode,
            )
        )

    for p in (ROOT / "IDEAM/streamflow/subdaily").glob("Q_*_hourly.csv.gz"):
        add("IDEAM", p.name.split("_")[1], p, "CAUDAL_H", "subdaily")
    for p in (ROOT / "DGA/streamflow/subdaily").glob("Q_*_online_instantaneous.csv.gz"):
        add(
            "DGA",
            p.name.split("_")[1],
            p,
            "online_instantaneous",
            "irregular",
            native_mode=True,
        )
    for p in (ROOT / "INA/acquisition/subdaily_2026-11-26/streamflow").glob("Q_*.csv"):
        m = re.match(r"Q_(.+)_series_(\d+)_var_(\d+)_proc_(\d+)\.csv", p.name)
        if m:
            add(
                "INA",
                m[1],
                p,
                f"var_{m[3]}_proc_{m[4]}_series_{m[2]}:snapshot_2026_11_26",
                "subdaily" if m[3] == "87" else "irregular",
                dc="timestart_source",
                native_mode=m[3] != "87",
            )
    for p in (ROOT / "SENAMHI_PERU/streamflow/native_backfill").glob("Q_*.csv.gz"):
        add(
            "SENAMHI_PERU",
            p.name.split("_")[1],
            p,
            "PHISIS_native_2000_2019_backfill",
            "irregular",
            native_mode=True,
        )
    for p in (
        ROOT
        / "HYDROPORTAIL_FRENCH_GUIANA/streamflow/instantaneous_recent_2026_11_26/station"
    ).glob("Q_*.csv.gz"):
        add(
            "HYDROPORTAIL_FRENCH_GUIANA",
            p.name.split("_")[1],
            p,
            "instantaneous_recent_2026_11_26",
            "subdaily",
        )
    for p in (ROOT / "HIDROWEB/streamflow/subdaily_retry").glob("Q_*.csv.gz"):
        add(
            "HIDROWEB",
            p.name.split("_")[1],
            p,
            "telemetry_retry_2026_11_26",
            "subdaily",
        )
    for p in (ROOT / "CVC/streamflow/hourly").glob("Q_*.csv.gz"):
        add("CVC", p.name.split("_")[1], p, "hourly_mean_2026_11_03", "subdaily")
    from peru_station_identity import correct

    rows = correct(rows)
    from station_country_overrides import apply as apply_country_override

    for row in rows.values():
        apply_country_override(row)
    from provider_recovery import apply as apply_recovery

    return apply_recovery(rows)


def coordinates(row):
    try:
        return (
            all(math.isfinite(float(row[k])) for k in ["latitude", "longitude"])
            and abs(float(row["latitude"])) <= 90
            and abs(float(row["longitude"])) <= 180
        )
    except (ValueError, TypeError, KeyError):
        return False


def stats(days):
    n = len(days)
    answer = dict(
        valid_measurement_days=n,
        measurement_days=n,
        quality_screened_measurement_days=n,
        effective_years=n / 365.25,
    )
    if not n:
        return dict(
            answer,
            first_observation="",
            last_observation="",
            first_valid_observation="",
            last_valid_observation="",
            years_with_data=0,
            record_span_years=0,
            coverage_fraction_of_record_span=0,
            longest_internal_gap_days=0,
            longest_run_ge_90pct_years=0,
            years_ge_10pct=0,
            years_ge_20pct=0,
            years_ge_80pct=0,
            years_ge_90pct=0,
            years_ge_95pct=0,
            years_100pct=0,
            qualifying_years_ge_20pct="",
            annual_valid_days_json="{}",
            current_year_measurement_days=0,
            valid_measurement_days_from_1980=0,
            valid_data_in_2026=False,
            valid_data_from_1980=False,
            operational_status="Not confirmed from 2026 data",
            is_operational=False,
        )
    dates = days.astype("datetime64[D]")
    years = dates.astype("datetime64[Y]").astype(int) + 1970
    ys, counts = np.unique(years, return_counts=True)
    modern = int((dates >= np.datetime64("1980-01-01")).sum())
    span = int(days[-1] - days[0]) + 1
    annual = {int(y): int(c) for y, c in zip(ys, counts)}
    qual = {
        p: [
            int(y)
            for y, c in annual.items()
            if 100 * c / (366 if calendar.isleap(y) else 365) >= p
        ]
        for p in [10, 20, 80, 90, 95, 100]
    }
    longest = run = 0
    prev = None
    for y in qual[90]:
        run = run + 1 if prev == y - 1 else 1
        longest = max(longest, run)
        prev = y
    answer.update(
        first_observation=str(dates[0]),
        last_observation=str(dates[-1]),
        first_valid_observation=str(dates[0]),
        last_valid_observation=str(dates[-1]),
        years_with_data=len(annual),
        record_span_years=span / 365.25,
        coverage_fraction_of_record_span=n / span,
        longest_internal_gap_days=int(np.diff(days).max() - 1) if n > 1 else 0,
        longest_run_ge_90pct_years=longest,
        valid_measurement_days_from_1980=modern,
        valid_data_from_1980=modern > 0,
        current_year_measurement_days=int((years == 2026).sum()),
        valid_data_in_2026=bool((years == 2026).any()),
        is_operational=bool((years == 2026).any()),
        operational_status=(
            "Operational" if (years == 2026).any() else "No measurement in 2026"
        ),
        operational_definition="At least one valid measured date in 2026",
        annual_valid_days_json=jt(annual),
        qualifying_years_ge_20pct=";".join(map(str, qual[20])),
    )
    for p in [10, 20, 80, 90, 95]:
        answer[f"years_ge_{p}pct"] = len(qual[p])
    answer["years_100pct"] = len(qual[100])
    return answer


def historical(days):
    if len(days) < 1827:
        return {}
    first = pd.Timestamp(np.datetime64(int(days[0]), "D"))
    last = pd.Timestamp(np.datetime64(int(days[-1]), "D"))
    starts = pd.date_range(
        first - pd.DateOffset(years=10) + pd.Timedelta(days=1), last, freq="D"
    )
    a = starts.to_numpy(dtype="datetime64[D]").astype("int64")
    b = (
        (starts + pd.DateOffset(years=10))
        .to_numpy(dtype="datetime64[D]")
        .astype("int64")
    )
    valid = b <= int(np.datetime64("1980-01-01", "D").astype(int))
    a, b = a[valid], b[valid]
    counts = np.searchsorted(days, b) - np.searchsorted(days, a)
    i = int(np.lexsort((a, b - a, -counts))[0])
    count = int(counts[i])
    return dict(
        historical_window_start=str(np.datetime64(int(a[i]), "D")),
        historical_window_end=str(np.datetime64(int(b[i] - 1), "D")),
        historical_window_measured_days=count,
        historical_window_calendar_days=int(b[i] - a[i]),
        historical_window_effective_years=count / 365.25,
        historical_window_coverage_pct=100 * count / int(b[i] - a[i]),
        historical_window_passes=count >= 1827,
    )


def assess(row, reader):
    assert_allowed(row)
    clean = {k: v for k, v in row.items() if not k.startswith("_")}
    # Original inventory QC row counts describe the earlier combined snapshot.
    # Preserve them explicitly rather than presenting them as timestep-specific.
    old_qc_fields = [
        "numeric_value_rows",
        "missing_or_nonnumeric_rows",
        "invalid_date_rows",
        "negative_value_rows",
        "zero_value_rows",
        "future_value_rows",
        "duplicate_daily_date_rows",
        "explicit_invalid_quality_rows",
        "before_station_start_rows",
        "source_quality_counts_json",
        "monthly_numeric_months",
    ]
    clean["previous_all_timestep_quality_summary_json"] = jt(
        {k: clean.pop(k) for k in old_qc_fields if k in clean}
    )
    allparts = {g: [] for g in GROUPS}
    products = []
    product_groups = []
    errors = []
    # Zero-data and invalid-coordinate inventory entries remain auditable. A source
    # with newly downloaded files is assessed even when the old snapshot was empty.
    coord = coordinates(row)
    jobs = row["_base_jobs"] + row["_new_jobs"]
    if coord or row["source"] == "HYDROSHARE_Venezuela":
        for job in jobs:
            try:
                groups, meta = reader.product(row, job)
                if groups is None:
                    errors.append(meta)
                    continue
                for group, days in groups.items():
                    if len(days):
                        allparts[group].append(days)
                products.append(meta)
                product_groups.append(groups)
            except Exception as e:
                errors.append(
                    dict(source_path=job["path"], error=f"{type(e).__name__}: {e}")
                )
    if row["source"] == "INA":
        selected = {g: select_ina_products(products, g) for g in ["daily", "subdaily"]}
        for g in ["daily", "subdaily"]:
            allparts[g] = [
                groups[g] for i, groups in enumerate(product_groups) if i in selected[g]
            ]
        products = [
            dict(
                meta,
                group_valid_days={
                    g: (
                        count if g == "occasional" or i in selected.get(g, set()) else 0
                    )
                    for g, count in meta["group_valid_days"].items()
                },
                ina_product_policy=INA_POLICY_VERSION,
            )
            for i, meta in enumerate(products)
        ]
        clean["ina_product_policy_version"] = INA_POLICY_VERSION
        clean["ina_original_product_definitions_json"] = jt(jobs)
    arrays = {g: union(v) for g, v in allparts.items()}
    records = []
    for group in ["daily", "subdaily"]:
        from provider_recovery import position_for_timestep

        r = dict(clean, **stats(arrays[group]))
        r.update(position_for_timestep(row, group))
        n = len(arrays[group])
        modern = r["valid_measurement_days_from_1980"]
        h = historical(arrays[group]) if n and not modern else {}
        r.update(h)
        keep = coord and (
            modern >= 366 or (modern == 0 and h.get("historical_window_passes", False))
        )
        reason = (
            "Keep: at least 366 valid measured dates from 1980 onward"
            if keep and modern >= 366
            else (
                "Keep: at least 1827 valid measured dates in ten calendar years entirely before 1980"
                if keep
                else (
                    "Remove: no valid primary coordinates"
                    if not coord
                    else (
                        "Remove: no valid measured dates in this timestep"
                        if n == 0
                        else (
                            "Remove: fewer than 366 valid measured dates from 1980 onward"
                            if modern
                            else "Remove: fewer than 1827 measured dates in any ten-year pre1980 window"
                        )
                    )
                )
            )
        )
        scoped = []
        for product in products:
            count = product["group_valid_days"][group]
            if count:
                j = dict(product["definition"])
                j["assigned_timestep"] = group
                j["assigned_valid_measurement_days"] = count
                j["date_group_cache"] = os.path.relpath(
                    CACHE
                    / (
                        hashlib.sha256(jt(product["state"]).encode()).hexdigest()
                        + ".npz"
                    ),
                    PROJECT,
                )
                j["measurement_days"] = count
                scoped.append(j)
        r.update(
            timestep=group,
            operational_definition="At least one valid measured date in 2026",
            has_current_year_data=r.get("valid_data_in_2026", False),
            has_data_from_1980_onward=modern > 0,
            has_five_years_ge_20pct=int(r.get("years_ge_20pct", 0)) >= 5,
            passes_pre1980_rule=h.get("historical_window_passes", False),
            overlapping_daily_subdaily_days=0,
            physical_station_duplicates_removed=False,
            assessment_date=ASOF,
            source_has_valid_coordinates=coord,
            eligible_numeric_and_coordinates=coord and n > 0,
            selection_result="Keep" if keep else "Exclude",
            selection_rule=(
                "keep_366_valid_days_from_1980"
                if keep and modern >= 366
                else (
                    "keep_1827_valid_days_in_historical_10year_window"
                    if keep
                    else "remove_"
                    + (
                        "no_coordinates"
                        if not coord
                        else (
                            "no_data" if not n else "insufficient_timestep_availability"
                        )
                    )
                )
            ),
            selection_reason=reason,
            selection_filter_step=3 if coord and n else 2,
            post1980_required_measured_days=366,
            historical_required_measured_days=1827,
            availability_policy_version="independent_timestep_source_availability_v2",
            availability_checked_before_duplicates=True,
            duplicates_evaluated=False,
            has_downloaded_discharge=n > 0,
            has_daily_data=group == "daily" and n > 0,
            has_subdaily_native_data=group == "subdaily" and n > 0,
            daily_measurement_days=n if group == "daily" else 0,
            subdaily_measurement_days=n if group == "subdaily" else 0,
            series_definitions_json=jt(scoped),
            observation_access_issues_json=jt(errors),
            source_total_occasional_valid_dates=len(arrays["occasional"]),
            previous_all_timestep_assessment_date=row.get("assessment_date", ""),
            quality_notes="Numeric finite source values; declared fill values, explicit invalid flags and pre-station-start values excluded. Native daily cadence does not imply a daily mean. Different providers and timesteps are not pooled for eligibility.",
        )
        records.append(r)
    path = (
        V2
        / "work/source_dates"
        / (hashlib.sha256(row["source_station_key"].encode()).hexdigest() + ".npz")
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("wb") as f:
        np.savez_compressed(f, **arrays)
    return records, products, errors


def build(workers=4):
    for p in [CACHE, V2 / "audit", V2 / "work/source_dates"]:
        p.mkdir(parents=True, exist_ok=True)
    rows = load_sources()
    assert all(allowed(r) for r in rows.values())
    exclusions = []
    for group in []:
        inventory = SNAPSHOT / "station_inventories" / (group + "_raw_stations.csv")
        with inventory.open(encoding="utf-8-sig") as f:
            counts = Counter(r["source"] for r in csv.DictReader(f))
        exclusions.extend(
            dict(
                source=source,
                dataset_group=group,
                inventory_entries=n,
                reason="Reference dataset excluded before coordinates, data assessment and identity matching; preserved outside the release for later comparison",
            )
            for source, n in sorted(counts.items())
        )
    savecsv(V2 / "audit/source_scope_exclusions.csv", exclusions)
    savejson(
        V2 / "audit/source_scope_summary.json",
        dict(
            version=SOURCE_SCOPE_VERSION,
            local_inventory_entries=len(rows),
            excluded_reference_inventory_entries=sum(
                r["inventory_entries"] for r in exclusions
            ),
            excluded_reference_sources=exclusions,
            reference_data_used=False,
        ),
    )
    reader = Reader()
    records = []
    products = []
    issues = []
    savejson(
        V2 / "audit/source_assessment_plan.json",
        dict(
            source_scope=SOURCE_SCOPE_VERSION,
            source_entries=len(rows),
            base_products=sum(len(x["_base_jobs"]) for x in rows.values()),
            new_products=sum(len(x["_new_jobs"]) for x in rows.values()),
            assessment_date=ASOF,
        ),
    )
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = {
            pool.submit(assess, r, reader): r["source_station_key"]
            for r in rows.values()
        }
        for n, f in enumerate(as_completed(futures), 1):
            r, p, e = f.result()
            records.extend(r)
            products.extend(p)
            issues.extend(dict(source_station_key=futures[f], **x) for x in e)
            if n % 500 == 0 or n == len(rows):
                status = dict(
                    done=n,
                    planned=len(rows),
                    assessed_products=len(products),
                    access_or_parse_issues=len(issues),
                    retained_daily=sum(
                        x["selection_result"] == "Keep" and x["timestep"] == "daily"
                        for x in records
                    ),
                    retained_subdaily=sum(
                        x["selection_result"] == "Keep" and x["timestep"] == "subdaily"
                        for x in records
                    ),
                )
                savejson(V2 / "audit/source_assessment_progress.json", status)
                print(status, flush=True)
    for group in ["daily", "subdaily"]:
        data = sorted(
            (r for r in records if r["timestep"] == group),
            key=lambda r: r["source_station_key"],
        )
        savecsv(V2 / "audit" / f"raw_source_stations_{group}.csv.gz", data)
        savecsv(
            V2 / "audit" / f"filtered_sources_{group}.csv",
            [r for r in data if r["selection_result"] == "Keep"],
        )
        savecsv(
            V2 / "audit" / f"removed_sources_{group}.csv.gz",
            [r for r in data if r["selection_result"] != "Keep"],
        )
    savejson(V2 / "audit/product_assessments.json", products)
    savejson(V2 / "audit/source_observation_issues.json", issues)
    savejson(V2 / "audit/verified_original_source_snapshots.json", reader.verified)
    print("Source timestep assessment finished", flush=True)


if __name__ == "__main__":
    build()
