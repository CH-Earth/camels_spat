"""Compare synchronized original daily values; never aggregate native observations.

Called in the installed scientific environment for NetCDF support. Output is
support evidence, never an instruction to merge. Fingerprinted comparisons
are cached for reproducible fast rebuilds.
"""

from config import PACKAGE, SUPPORT, WORK, PROJECT_ROOT, RAW_ROOT


from pathlib import Path
from collections import OrderedDict
import hashlib, json, math, os, sys

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
import pandas as pd
from netCDF4 import Dataset, num2date
from workflow_paths import ROOT, DEDUP

VERSION = "aligned_value_agreement_kge2009_v2"
FLAGS = [
    "quality_flag",
    "libelle_qualification",
    "libelle_qualification_obs",
    "before_station_start_source",
    "before_station_start_month_source",
]


def jobs(row):
    if row["source"] == "ONS" and (not row["station_code"].startswith("F_")):
        return []
    found = []
    for j in json.loads(row["series_definitions_json"]):
        product = j["product"].lower()
        if (
            j["grain"] not in {"daily", "subdaily", "irregular"}
            or int(j.get("measurement_days", 0)) == 0
        ):
            continue
        if any(
            (
                t in product
                for t in [
                    "minimum",
                    "maximum",
                    "daily_min",
                    "daily_max",
                    "natural",
                    "reservoir",
                    "increment",
                    "mediaincr",
                ]
            )
        ):
            continue
        found.append(j)
    return sorted(
        found,
        key=lambda j: (
            -int(j.get("measurement_days", 0)),
            j["path"],
            j["value_column"],
        ),
    )


def product_pairs(a, b):
    daily = [(x, y) for x in a for y in b if x["grain"] == y["grain"] == "daily"]
    if daily:
        return daily
    return [
        (x, y)
        for x in a
        for y in b
        if x["grain"] != "daily"
        and y["grain"] != "daily"
        and (
            x["product"] == y["product"]
            or ("instantaneous" in x["product"] and "instantaneous" in y["product"])
        )
    ]


def kge(x, y):
    empty = dict(
        kge_2009_left_reference=None,
        kge_2009_right_reference=None,
        kge_2009_min=None,
        kge_correlation=None,
        kge_std_ratio_right_over_left=None,
        kge_mean_ratio_right_over_left=None,
        kge_method="Original unweighted KGE (2009); minimum of both reference directions; untransformed discharge",
    )
    if len(x) < 2:
        return dict(
            empty, kge_status="Unavailable: fewer than two aligned observations"
        )
    (mx, my) = (float(np.mean(x)), float(np.mean(y)))
    (sx, sy) = (float(np.std(x)), float(np.std(y)))
    if mx == 0 or my == 0:
        return dict(empty, kge_status="Undefined: zero mean in one or both records")
    if sx == 0 or sy == 0:
        return dict(
            empty, kge_status="Undefined: constant record in one or both records"
        )
    r = float(np.clip(np.corrcoef(x, y)[0, 1], -1, 1))
    alpha = sy / sx
    beta = my / mx
    left = 1 - math.sqrt((r - 1) ** 2 + (alpha - 1) ** 2 + (beta - 1) ** 2)
    right = 1 - math.sqrt((r - 1) ** 2 + (1 / alpha - 1) ** 2 + (1 / beta - 1) ** 2)
    return dict(
        empty,
        kge_2009_left_reference=left,
        kge_2009_right_reference=right,
        kge_2009_min=min(left, right),
        kge_correlation=r,
        kge_std_ratio_right_over_left=alpha,
        kge_mean_ratio_right_over_left=beta,
        kge_status="Calculated",
    )


def metric(x, y, days):
    n = len(x)
    if not n:
        return dict(
            overlap_days=0,
            overlap_observations=0,
            value_evidence="No overlapping valid observations",
            **kge(x, y),
            kge_adequate_overlap=False,
        )
    count_days = len(np.unique(days.astype("datetime64[D]")))
    error = np.abs(x - y)
    scale = np.maximum(np.abs(x), np.abs(y))
    close = error <= np.maximum(0.01, 0.01 * scale)
    nonzero = (np.abs(x) > 0.01) | (np.abs(y) > 0.01)
    variation = min(len(np.unique(x)), len(np.unique(y)))
    spreadx = float(np.std(x))
    spready = float(np.std(y))
    r = float(np.corrcoef(x, y)[0, 1]) if spreadx > 0 and spready > 0 else None
    rel = float(np.median(error / np.maximum(scale, 0.01)))
    nonzero_days = len(np.unique(days[nonzero].astype("datetime64[D]")))
    enough = count_days >= 365 and nonzero_days >= 100 and (variation >= 20)
    strong = enough and close.mean() >= 0.99 and (rel <= 0.005)
    result = dict(
        overlap_days=count_days,
        overlap_observations=n,
        overlap_first=str(days[0]),
        overlap_last=str(days[-1]),
        overlap_calendar_years=len(np.unique(days.astype("datetime64[Y]"))),
        exact_value_fraction=float(np.mean(x == y)),
        within_1pct_or_0_01_m3s_fraction=float(close.mean()),
        median_relative_absolute_difference=rel,
        median_absolute_difference_m3s=float(np.median(error)),
        pearson_r=r,
        nonzero_overlap_days=nonzero_days,
        minimum_distinct_values=variation,
        **kge(x, y),
        kge_adequate_overlap=enough,
        value_evidence=(
            "Strong agreement in aligned recorded values"
            if strong
            else (
                "Insufficient or low-variation overlap"
                if not enough
                else "Aligned values differ; correlation alone does not establish identity"
            )
        ),
    )
    return result


def load(j, row, nc_cache):
    p = ROOT / j["path"]
    st = p.stat()
    before = (st.st_size, st.st_mtime_ns)
    if j.get("format") == "NetCDF":
        cachekey = (j["path"], j["date_column"])
        with Dataset(p) as ds:
            ids = np.asarray(ds.variables[j["station_dimension"]][:])
            indices = np.flatnonzero(ids == j["station_coordinate"])
            assert len(indices) == 1
            q = np.asarray(
                np.ma.filled(
                    ds.variables[j["value_column"]][:, int(indices[0])], np.nan
                ),
                float,
            )
            if cachekey not in nc_cache:
                tv = ds.variables[j["date_column"]]
                times = num2date(
                    tv[:],
                    tv.units,
                    calendar=getattr(tv, "calendar", "standard"),
                    only_use_cftime_datetimes=False,
                    only_use_python_datetimes=True,
                )
                nc_cache[cachekey] = np.array(
                    [t.strftime("%Y-%m-%d") for t in times], dtype="datetime64[D]"
                )
        days = nc_cache[cachekey].astype("datetime64[s]")
        valid = np.ones(len(q), bool)
        for missing in j.get("missing_values", []):
            valid &= q != float(missing)
    else:
        columns = [j["date_column"], j["value_column"]]
        frame = pd.read_csv(
            p, dtype=str, keep_default_na=False, usecols=lambda c: c in columns + FLAGS
        )
        text = (
            frame[j["date_column"]].str.slice(0, 10)
            if j["grain"] == "daily"
            else frame[j["date_column"]].str.replace(
                "(?:Z|[+-]\\d{2}:?\\d{2})\\s*$", "", regex=True
            )
        )
        days = pd.to_datetime(text, format="ISO8601", errors="coerce").to_numpy(
            dtype="datetime64[s]" if j["grain"] == "daily" else "datetime64[ns]"
        )
        q = pd.to_numeric(frame[j["value_column"]], errors="coerce").to_numpy(float)
        valid = np.ones(len(q), bool)
        for flag in FLAGS:
            if flag not in frame:
                continue
            if flag.startswith("before_"):
                valid &= ~frame[flag].str.lower().eq("true").to_numpy()
            else:
                valid &= (
                    ~frame[flag]
                    .str.lower()
                    .str.contains(
                        "invalide|invalid|rechazad|incorrect|mauvaise", regex=True
                    )
                    .to_numpy()
                )
    dates = days.astype("datetime64[D]")
    valid &= (
        np.isfinite(q)
        & (q >= 0)
        & ~np.isnat(days)
        & (dates >= np.datetime64("1800-01-01"))
        & (dates <= np.datetime64(row["assessment_date"]))
    )
    frame = pd.DataFrame({"day": days[valid], "q": q[valid]})
    byday = frame.groupby("day", sort=True)["q"]
    bounds = byday.agg(["min", "max"])
    bounds = bounds[bounds["min"] == bounds["max"]]
    assert (p.stat().st_size, p.stat().st_mtime_ns) == before
    return (
        bounds.index.to_numpy(
            dtype="datetime64[s]" if j["grain"] == "daily" else "datetime64[ns]"
        ),
        bounds["min"].to_numpy(float),
    )


def observation_path(job):
    """Fingerprint the actual source copy admitted by this run's reader."""
    if job.get("date_group_cache"):
        from release_paths import project_path

        meta = json.loads(
            project_path(job["date_group_cache"]).with_suffix(".json").read_text()
        )
        return project_path(meta["observation_path"])
    return ROOT / job["path"]


def compare(tasks, rows, cache_path=None, max_cached_series=None):
    cache = (
        Path(cache_path)
        if cache_path is not None
        else DEDUP / "support/discharge_comparison_cache.json"
    )
    saved = json.loads(cache.read_text()) if cache.is_file() else {}
    used = {}
    series = OrderedDict()
    nc_cache = {}
    results = []
    for i, t in enumerate(tasks):
        (a, b) = (rows[t["left"]], rows[t["right"]])
        (ja, jb) = (jobs(a), jobs(b))
        compatible = product_pairs(ja, jb)
        identity = dict(
            version=VERSION,
            left=t["left"],
            right=t["right"],
            assessment_date=a["assessment_date"],
            products=[
                dict(
                    job=j,
                    bytes=observation_path(j).stat().st_size,
                    mtime_ns=observation_path(j).stat().st_mtime_ns,
                )
                for j in ja + jb
            ],
        )
        if compatible and compatible[0][0]["grain"] != "daily":
            identity["native_timestamp_precision"] = "ns_unshifted_source_clock"
        digest = hashlib.sha256(
            json.dumps(identity, sort_keys=True).encode()
        ).hexdigest()
        if digest in saved:
            result = saved[digest]
        elif not compatible:
            result = dict(
                value_evidence="No compatible downloaded observed products",
                overlap_days=0,
                overlap_observations=0,
                **kge(np.array([]), np.array([])),
                kge_adequate_overlap=False,
            )
            result["kge_status"] = "Unavailable: no compatible observed product pair"
        else:
            comparisons = []
            for xj, yj in compatible:
                values = []
                for j, row in [(xj, a), (yj, b)]:
                    sk = json.dumps([j, row["assessment_date"]], sort_keys=True)
                    if sk not in series:
                        series[sk] = load(j, row, nc_cache)
                    series.move_to_end(sk)
                    values.append(series[sk])
                ((xd, x), (yd, y)) = values
                (common, ix, iy) = np.intersect1d(xd, yd, return_indices=True)
                comparisons.append(
                    dict(
                        metric(x[ix], y[iy], common),
                        left_product_json=json.dumps(xj),
                        right_product_json=json.dumps(yj),
                        comparison_timestep=(
                            "daily"
                            if xj["grain"] == "daily"
                            else "native_exact_timestamps"
                        ),
                    )
                )
            result = max(
                comparisons,
                key=lambda r: (r["overlap_days"], r["overlap_observations"]),
            )
            result["products_compared"] = len(comparisons)
            result["product_comparisons_json"] = json.dumps(
                comparisons, ensure_ascii=False
            )
            result["alignment"] = (
                "Original recorded date for daily products; exact source timestamps for compatible native products; no shifts, averaging or timezone conversion"
            )
            result["compatibility"] = (
                "Daily observed products preferred; otherwise matching native product types; extrema, incremental, reservoir and naturalized products excluded; unspecified aggregation remains unverified"
            )
        used[digest] = result
        results.append(
            dict(
                left_source_station_key=t["left"],
                right_source_station_key=t["right"],
                comparison_fingerprint=digest,
                **result,
            )
        )
        if max_cached_series:
            while len(series) > max_cached_series:
                series.popitem(last=False)
        if (i + 1) % 100 == 0:
            print(
                f"Aligned-value and KGE comparisons: {i + 1}/{len(tasks)}", flush=True
            )
    saved.update(used)
    cache.write_text(json.dumps(saved, ensure_ascii=False))
    return results


if __name__ == "__main__":
    request = json.loads(Path(sys.argv[1]).read_text())
    rows = {r["source_station_key"]: r for r in request["rows"]}
    Path(sys.argv[2]).write_text(
        json.dumps(compare(request["pairs"], rows), ensure_ascii=False)
    )
