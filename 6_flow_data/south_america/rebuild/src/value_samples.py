"""Compare original valid discharge values at fixed timestamps in every product."""

from pathlib import Path
from functools import lru_cache
import csv, gzip, json, re
import numpy as np
import pandas as pd
from config import SUPPORT

FLAGS = {
    "is_valid_numeric_q",
    "quality_flag",
    "libelle_qualification",
    "libelle_qualification_obs",
    "before_station_start_source",
    "before_station_start_month_source",
}


def valid_chunks(path, definition):
    columns = {"timestamp", "discharge_m3_s"} | FLAGS
    with pd.read_csv(
        path,
        dtype=str,
        keep_default_na=False,
        usecols=lambda c: c in columns,
        chunksize=4096,
    ) as reader:
        for frame in reader:
            text = frame.timestamp.str.replace(
                r"(?:Z|[+-]\d{2}:?\d{2})\s*$", "", regex=True
            )
            dates = pd.to_datetime(text, format="ISO8601", errors="coerce").to_numpy(
                dtype="datetime64[ns]"
            )
            values = pd.to_numeric(frame.discharge_m3_s, errors="coerce").to_numpy(
                float
            )
            good = ~np.isnat(dates) & np.isfinite(values)
            if (
                str(
                    definition.get(
                        "nonnegative_only",
                        definition.get("nonnegative_discharge_only", False),
                    )
                ).lower()
                == "true"
            ):
                good &= values >= 0
            fills = definition.get(
                "missing_values", definition.get("missing_values_json", "[]")
            )
            if isinstance(fills, str):
                fills = json.loads(fills or "[]")
            for fill in fills:
                good &= values != float(fill)
            for flag in FLAGS & set(frame):
                if flag == "is_valid_numeric_q":
                    good &= frame[flag].str.lower().eq("true").to_numpy()
                elif flag.startswith("before_"):
                    good &= ~frame[flag].str.lower().eq("true").to_numpy()
                else:
                    good &= (
                        ~frame[flag]
                        .str.lower()
                        .str.contains(
                            "invalide|invalid|rechazad|incorrect|mauvaise", regex=True
                        )
                        .to_numpy()
                    )
            yield dates[good].astype("int64"), values[good]


def sample(path, valid_dates, definition, limit=32):
    rows = []
    seen = set()
    for times, values in valid_chunks(path, definition):
        keep = np.isin(times // 86_400_000_000_000, valid_dates)
        for stamp, value in zip(times[keep], values[keep]):
            pair = (int(stamp), float(value))
            if pair not in seen:
                rows.append(pair)
                seen.add(pair)
            if len(rows) == limit:
                return rows
    return rows


@lru_cache(maxsize=1)
def fixtures():
    with gzip.open(SUPPORT / "expected_discharge_samples.json.gz", "rt") as f:
        return json.load(f)


@lru_cache(maxsize=1)
def identifiers():
    with gzip.open(SUPPORT / "product_identifiers.csv.gz", "rt") as f:
        return {
            (
                r["timestep"],
                r["source_station_key"],
                r["product"],
                r["date_column"],
                r["value_column"],
                r["original_filename"],
            ): r["product_id"]
            for r in csv.DictReader(f)
        }


def verify_export(group, key, definition, path):
    signature = (
        group,
        key,
        definition["product"],
        definition["date_column"],
        definition["value_column"],
        Path(definition["path"]).name,
    )
    pid = identifiers()[signature]
    expected = fixtures()[pid]
    assert expected, (pid, "No valid original value samples")
    product = definition["product"].lower()
    daily_statistic = (
        group == "daily"
        and not definition.get("native_cadence_classified", False)
        and (
            "daily_mean" in product
            or "daily_min" in product
            or "daily_max" in product
            or product.startswith("var_40_")
            or definition["value_column"].lower() == "val_vazaomedia"
        )
    )

    def clock(stamp):
        return int(stamp) // 86_400_000_000_000 if daily_statistic else int(stamp)

    pending = {i: (clock(t), float(q)) for i, (t, q) in enumerate(expected)}
    target_times = np.array([p[0] for p in pending.values()], dtype="int64")
    for times, values in valid_chunks(path, definition):
        if daily_statistic:
            times = times // 86_400_000_000_000
        keep = np.isin(times, target_times)
        times, values = times[keep], values[keep]
        for i, (stamp, value) in list(pending.items()):
            q = values[times == stamp]
            if len(q) and np.isclose(q, value, rtol=1e-9, atol=1e-10).any():
                del pending[i]
        if not pending:
            return len(expected)
    raise AssertionError(
        (pid, "Original measured values missing or changed", list(pending.values())[:3])
    )
