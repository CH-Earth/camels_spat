#!/usr/bin/env python3
"""Frozen v2 cadence, availability and historical-window functions for v3 DGA."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from config import PACKAGE, SUPPORT, WORK, PROJECT_ROOT, RAW_ROOT


import calendar, json
import numpy as np
import pandas as pd

GROUPS = ["daily", "subdaily", "occasional"]


def jt(x):
    return json.dumps(x, sort_keys=True, ensure_ascii=False, separators=(",", ":"))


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
