#!/usr/bin/env python3
"""Regenerate daily and subdaily v4 availability plots from five local inputs.

Run: python plot_data_availability.py
Inputs are under inputs/. Figures and maps are written separately by timestep.
No raw time series or external project folders are read. PNG only; no PDFs.
"""
from pathlib import Path
import calendar, json, hashlib
from textwrap import fill
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
from matplotlib.colors import Normalize
from matplotlib.collections import PolyCollection
from matplotlib.ticker import MultipleLocator

# Everything is read from this folder; no v4 directory is needed to run it.
ROOT = Path(__file__).resolve().parent
INPUTS = ROOT / "inputs"
BOUNDARIES = INPUTS / "map_boundaries/ne_110m_admin_0_countries.geojson"
EXTENT = (-84, -32, -58, 14)
# Source assessment ends on 3 December 2026; the exclusive bound is frozen.
ASSESSMENT_END_EXCLUSIVE = np.datetime64("2026-12-04")


def country_polygons():
    """Keep country polygons intersecting the view; ignore distant island parts."""
    features = json.loads(BOUNDARIES.read_text())["features"]
    polygons = []
    for feature in features:
        geometry = feature["geometry"]
        items = (
            [geometry["coordinates"]]
            if geometry["type"] == "Polygon"
            else geometry["coordinates"]
        )
        for item in items:
            ring = np.asarray(item[0], dtype=float)
            if (
                ring[:, 0].max() >= EXTENT[0]
                and ring[:, 0].min() <= EXTENT[1]
                and ring[:, 1].max() >= EXTENT[2]
                and ring[:, 1].min() <= EXTENT[3]
            ):
                polygons.append(ring)
    return polygons


def canvas(polygons, title):
    fig, ax = plt.subplots(figsize=(7.8, 9.6))
    fig.set_facecolor("white")
    ax.set_facecolor("white")
    ax.add_collection(
        PolyCollection(
            polygons, facecolors="0.97", edgecolors="0.55", linewidths=0.5, zorder=0
        )
    )
    ax.set(
        xlim=EXTENT[:2],
        ylim=EXTENT[2:],
        xlabel="Longitude (degrees)",
        ylabel="Latitude (degrees)",
    )
    ax.set_aspect("equal", adjustable="box")
    ax.set_axisbelow(True)
    ax.grid(True, color="0.83", linewidth=0.5)
    ax.xaxis.set_major_locator(MultipleLocator(10))
    ax.yaxis.set_major_locator(MultipleLocator(10))
    ax.set_title("\n".join(fill(line, 54) for line in title.splitlines()))
    return fig, ax


def distribution(group, a, out):
    a = a[a.timestep == group].copy()
    annual = group == "subdaily"
    if annual:
        a = a[a.year >= 2000]
        a["period"] = a.year
    else:
        a["period"] = (a.year // 10) * 10
    f = a.groupby(["site_id", "period"], as_index=False).valid_measured_days.sum()
    periods = np.arange(
        int(f.period.min()), 2027 if annual else 2030, 1 if annual else 10
    )
    f["value"] = (
        f.valid_measured_days.to_numpy()
        / np.array([366 if calendar.isleap(int(y)) else 365 for y in f.period])
        * 100
        if annual
        else f.valid_measured_days / 365.25
    )
    edges = np.arange(0, 101, 10) if annual else np.arange(0, 11, 1)
    if not annual:
        edges[-1] = 1000000  # Last daily band is >=9 years, including leap decades.
    matrix = np.zeros((10, len(periods)), int)
    for i, y in enumerate(periods):
        matrix[:, i] = np.histogram(f.loc[f.period == y, "value"], edges)[0]
        assert matrix[:, i].sum() == len(f.loc[f.period == y])
    labels = (
        [f"{i*10}–<{(i+1)*10}%" for i in range(9)] + ["90–100%"]
        if annual
        else [f"{i}–<{i+1}" for i in range(9)] + ["≥9"]
    )
    xlabels = (
        [str(y) + ("\n(partial)" if y == 2026 else "") for y in periods]
        if annual
        else [
            f"{y}–{min(y+9,2026)}" + ("\n(partial)" if y == 2020 else "")
            for y in periods
        ]
    )
    fig, ax = plt.subplots(figsize=(max(12, len(periods) * 0.57), 6.8))
    im = ax.imshow(matrix, origin="lower", aspect="auto", cmap="Blues", vmin=0)
    ax.set(
        xticks=np.arange(len(periods)),
        xticklabels=xlabels,
        yticks=np.arange(10),
        yticklabels=labels,
        xlabel="Calendar year" if annual else "Calendar decade",
        ylabel=(
            "Calendar days with valid subdaily data (%)"
            if annual
            else "Effective years of valid daily data within decade"
        ),
        title=f"{group.capitalize()} stations by "
        + ("year and annual coverage" if annual else "decade and effective years"),
    )
    plt.setp(ax.get_xticklabels(), rotation=50, ha="right")
    for y in range(10):
        for x in range(len(periods)):
            ax.text(
                x,
                y,
                f"{matrix[y,x]:,}",
                ha="center",
                va="center",
                fontsize=7,
                color="white" if matrix[y, x] > 0.6 * matrix.max() else "black",
            )
    # Shade unattainable coverage above the elapsed part of the current period.
    elapsed = (
        ASSESSMENT_END_EXCLUSIVE
        - np.datetime64("2026-01-01" if annual else "2020-01-01")
    ).astype(int)
    available = elapsed / (365 if annual else 365.25) * (100 if annual else 1)
    for band in range(10):
        if edges[band] > available:
            ax.add_patch(
                Rectangle(
                    (len(periods) - 1.5, band - 0.5),
                    1,
                    1,
                    facecolor=".92",
                    edgecolor=".65",
                    hatch="///",
                    linewidth=0,
                )
            )
    if not annual:
        ax.legend(
            handles=[
                Patch(
                    facecolor=".92",
                    edgecolor=".65",
                    hatch="///",
                    label="Beyond elapsed portion of partial decade",
                )
            ],
            loc="lower left",
            bbox_to_anchor=(0, 1.08),
            frameon=False,
        )
    fig.colorbar(im, ax=ax, label="Number of stations")
    fig.tight_layout()
    fig.savefig(
        out / f"{group}_station_counts_heatmap.png", dpi=180, bbox_inches="tight"
    )
    plt.close(fig)
    bands = [matrix[2 * i : 2 * i + 2].sum(axis=0) for i in range(5)]
    names = (
        ["0–<20%", "20–<40%", "40–<60%", "60–<80%", "80–100%"]
        if annual
        else ["0–<2", "2–<4", "4–<6", "6–<8", "≥8"]
    )
    fig, ax = plt.subplots(figsize=(max(12, len(periods) * 0.57), 6.8))
    bottom = np.zeros(len(periods))
    colors = plt.get_cmap("viridis")(np.linspace(0.1, 0.9, 5))
    handles = []
    for c, b, n in zip(colors, bands, names):
        handles.append(
            ax.bar(np.arange(len(periods)), b, bottom=bottom, color=c, label=n)
        )
        bottom += b
    for i, n in enumerate(bottom):
        ax.text(i, n + max(bottom) * 0.015, f"{int(n):,}", ha="center", fontsize=8)
    ax.set(
        xticks=np.arange(len(periods)),
        xticklabels=xlabels,
        xlabel="Calendar year" if annual else "Calendar decade",
        ylabel="Stations with valid measured dates",
        title=f"{group.capitalize()} station counts by "
        + ("year and annual coverage" if annual else "decade and effective-year range"),
        ylim=(0, max(bottom) * 1.16),
    )
    plt.setp(ax.get_xticklabels(), rotation=50, ha="right")
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=".85", linewidth=0.6)
    ax.legend(
        handles[::-1],
        names[::-1],
        title="Calendar days measured" if annual else "Effective years within decade",
        loc="upper left",
    )
    fig.tight_layout()
    fig.savefig(
        out / f"{group}_station_counts_stacked.png", dpi=180, bbox_inches="tight"
    )
    plt.close(fig)
    pd.DataFrame(matrix.T, index=periods, columns=labels).to_csv(
        out / f"{group}_station_counts_heatmap.csv",
        index_label="year" if annual else "decade_start",
    )


def availability_plots(group, frame, out):
    metrics = {
        "start_year": "First measured year",
        "end_year": "Last measured year",
        "years_with_data": "Calendar years containing data",
        "effective_years": "Effective years of valid data",
        "valid_measured_days": "Valid measured dates",
        "valid_coverage_pct": "Measured dates within record span (%)",
    }
    for key, label in metrics.items():
        values = pd.to_numeric(frame[key], errors="coerce").dropna().to_numpy()
        median = float(np.median(values))
        for kind in ["histogram", "cdf"]:
            fig, ax = plt.subplots(figsize=(8, 5))
            ax.set_axisbelow(True)
            ax.grid(color=".85", linewidth=0.6)
            if kind == "histogram":
                bins = (
                    np.arange(np.floor(values.min()), np.ceil(values.max()) + 2)
                    if key in {"start_year", "end_year"}
                    else 30
                )
                ax.hist(values, bins=bins, color="tab:blue", edgecolor="white")
                ax.set_ylabel("Number of stations")
            else:
                ordered = np.sort(values)
                ax.step(
                    ordered,
                    np.arange(1, len(ordered) + 1) / len(ordered),
                    where="post",
                    color="tab:blue",
                )
                ax.set_ylabel("Cumulative fraction of stations")
                ax.set_ylim(0, 1)
            ax.axvline(
                median,
                color="black",
                linestyle="--",
                linewidth=1,
                label=f"Median: {median:,.2f}",
            )
            ax.legend()
            ax.set_xlabel(label)
            ax.set_title(
                f"{group.capitalize()}: {label.lower()} ({len(values):,} stations)"
            )
            fig.tight_layout()
            fig.savefig(out / f"{key}_{kind}.png", dpi=180)
            plt.close(fig)


def availability_maps(group, frame, out, extra_settings=None):
    settings = [
        ("effective_years", "Effective years of valid data", None),
        ("effective_years_2000_2019", "Effective years, 2000–2019", 20),
        ("start_year", "First measured year", None),
        ("end_year", "Last measured year", None),
    ]
    settings.extend(extra_settings or [])
    for key, title, maximum in settings:
        f = frame.sort_values(key)
        positive = f[f[key] > 0]
        zero = f[f[key] <= 0]
        fig, ax = canvas(
            country_polygons(),
            f"{group.capitalize()}: {title}\n{len(positive):,} stations",
        )
        if len(zero):
            ax.scatter(
                zero.longitude,
                zero.latitude,
                s=5,
                color=".8",
                linewidths=0,
                label=(
                    "At or below 20 effective years"
                    if key.endswith("_over_20")
                    else "No data in this window"
                ),
            )
            ax.legend(loc="lower left", fontsize=7)
        values = positive[key].to_numpy()
        lo = 0 if key.startswith("effective") else float(values.min())
        hi = maximum or float(values.max())
        norm = Normalize(lo, max(lo + 1, hi))
        points = ax.scatter(
            positive.longitude,
            positive.latitude,
            c=values,
            cmap="plasma_r",
            norm=norm,
            s=6,
            linewidths=0,
            zorder=3,
        )
        bar = fig.colorbar(points, ax=ax, fraction=0.045, pad=0.035, shrink=0.7)
        if key.startswith("effective"):
            ticks = np.linspace(0, hi, 5)
            bar.set_ticks(ticks, labels=[f"{x:,.0f} years" for x in ticks])
            bar.set_label("Effective years of valid data")
        else:
            bar.set_label("Calendar year")
        fig.tight_layout()
        fig.savefig(out / (key + ".png"), dpi=200, bbox_inches="tight")
        plt.close(fig)


def period_statistics(group, frame, annual, figures, maps):
    """Recreate earlier window/decade analyses without combining the two cadences."""
    a = annual[annual.timestep == group].copy()
    pivot = a.pivot(
        index="site_id", columns="year", values="valid_measured_days"
    ).fillna(0)

    def days_between(start, end):
        return pivot.loc[:, (pivot.columns >= start) & (pivot.columns <= end)].sum(
            axis=1
        )

    settings = []
    for start, end in [(1980, 2019), (1990, 2019)] + [
        (y, y + 9) for y in range(1980, 2020, 10)
    ]:
        key = f"effective_years_{start}_{end}"
        frame[key] = frame.site_id.map(days_between(start, end) / 365.25).fillna(0)
        settings.append((key, f"Effective years, {start}–{end}", end - start + 1))
    for start in [1980, 1990]:
        original = f"effective_years_{start}_2019"
        key = original + "_over_20"
        frame[key] = frame[original].where(frame[original] > 20, 0)
        settings.append(
            (key, f"More than 20 effective years, {start}–2019", 2020 - start)
        )
    for length in [20, 30]:
        years = np.arange(int(a.year.min()), 2027 - length + 1)
        counts = []
        for start in years:
            count = int((days_between(start, start + length - 1) >= 3652.5).sum())
            counts.append(count)
        results = pd.DataFrame(
            {
                "window_start": years,
                "window_end": years + length - 1,
                "stations_with_at_least_10_effective_years": counts,
                "partial_end_year": years + length - 1 == 2026,
            }
        )
        results.to_csv(
            figures / f"rolling_{length}_year_station_counts.csv", index=False
        )
        fig, ax = plt.subplots(figsize=(10, 5))
        ax.plot(years, counts, color="tab:blue")
        ax.grid(color=".85", linewidth=0.6)
        best = int(np.argmax(counts))
        ax.axvline(
            years[best],
            color="black",
            linestyle="--",
            linewidth=1,
            label=f"Maximum: {counts[best]:,} stations, {years[best]}–{years[best]+length-1}",
        )
        ax.set(
            xlabel=f"Start year of {length}-year window",
            ylabel="Number of stations",
            title=f"{group.capitalize()}: ≥10 effective years within {length}-year windows",
        )
        ax.legend()
        fig.tight_layout()
        fig.savefig(figures / f"rolling_{length}_year_station_counts.png", dpi=180)
        plt.close(fig)
    frame.to_csv(maps / "period_effective_years.csv", index=False)
    return settings


def publish_selection_figure(fig, path, dpi=200):
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=dpi, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def minimum_data_requirements(group, annual, outlets, outdir):
    """Count stations meeting integer-date requirements, without changing catalogues."""
    periods = [(1980, 2019), (1990, 2019), (2000, 2019)]
    if group != "outlets":
        a = annual.loc[annual.timestep == group]
        values = {
            (start, end): a.loc[a.year.between(start, end)]
            .groupby("site_id")
            .valid_measured_days.sum()
            for start, end in periods
        }
    else:
        values = {
            (start, end): outlets.set_index("site_id")[f"valid_days_{start}_{end}"]
            for start, end in periods
        }
    outdir.mkdir(parents=True, exist_ok=True)
    rows = []
    fig, ax = plt.subplots(figsize=(9, 5.5), facecolor="white")
    for start, end in periods:
        years = np.arange(1, end - start + 2)
        counts = []
        for minimum in years:
            required = int(np.ceil(float(minimum) * 365.25))
            count = int((values[start, end] >= required).sum())
            counts.append(count)
            rows.append(
                dict(
                    dataset=group,
                    period_start=start,
                    period_end=end,
                    minimum_effective_years=int(minimum),
                    minimum_distinct_dates=required,
                    comparison=">=",
                    stations=count,
                )
            )
        ax.plot(
            years,
            counts,
            marker="o",
            markersize=3,
            linewidth=1.5,
            label=f"{start}–{end}",
        )
    ax.axvline(
        20, color="black", linestyle="--", linewidth=1, label="20 effective years"
    )
    ax.grid(color=".85", linewidth=0.6)
    ax.set_axisbelow(True)
    label = "Unique outlets" if group == "outlets" else group.capitalize()
    ax.set(
        xlabel="Minimum effective years within the period (≥)",
        ylabel="Number of stations",
        title=f"{label}: stations retained by minimum data requirement",
        xlim=(1, 40),
        ylim=(0, None),
    )
    ax.legend()
    fig.tight_layout()
    pd.DataFrame(rows).to_csv(
        outdir / f"{group}_minimum_data_requirements.csv", index=False
    )
    publish_selection_figure(fig, outdir / f"{group}_minimum_data_requirements.png")


def outlet_window_map(frame, start, end, outdir, minimum_years=None, strict=False):
    """Use selected-outlet-source dates; combine date availability, never discharge."""
    key = f"valid_days_{start}_{end}"
    data = frame.sort_values(key).copy()
    if minimum_years is None:
        selected = data[key] > 0
        note = "No data in this window"
        title = f"Catchment outlets: effective years, {start}–{end}\n{int(selected.sum()):,} stations with data"
        suffix = ""
    else:
        required = (
            int(np.floor(minimum_years * 365.25)) + 1
            if strict
            else int(np.ceil(minimum_years * 365.25))
        )
        selected = data[key] >= required
        note = (
            f"At or below {minimum_years:g} effective years"
            if strict
            else f"Below {minimum_years:g} effective years"
        )
        symbol = ">" if strict else "≥"
        title = f"Catchment outlets: {symbol}{minimum_years:g} effective years, {start}–{end}\n{int(selected.sum()):,} selected stations"
        suffix = f"_{'more_than' if strict else 'at_least'}_{minimum_years:g}"
    fig, ax = canvas(country_polygons(), title)
    grey = data.loc[~selected]
    keep = data.loc[selected]
    if len(grey):
        ax.scatter(
            grey.longitude, grey.latitude, s=5, color=".8", linewidths=0, label=note
        )
        ax.legend(loc="lower left", fontsize=7)
    maximum = end - start + 1
    points = ax.scatter(
        keep.longitude,
        keep.latitude,
        c=keep[key] / 365.25,
        s=globals().get("MAP_POINT_SIZE", 6),
        linewidths=0,
        zorder=3,
        cmap=globals().get("MAP_CMAP", "plasma_r"),
        norm=Normalize(0, maximum),
    )
    bar = fig.colorbar(points, ax=ax, fraction=0.045, pad=0.035, shrink=0.7)
    ticks = list(range(0, maximum + 1, 10))
    bar.set_ticks(ticks, labels=[f"{y} years" for y in ticks])
    bar.set_label("Effective years of valid data")
    fig.tight_layout()
    publish_selection_figure(fig, outdir / f"outlets_{start}_{end}{suffix}.png")


def main():
    # Verify local input copies before plotting; no original v4 folder is read.
    provenance = json.loads((ROOT / "input_provenance.json").read_text())
    for item in provenance["input_files"]:
        path = ROOT / item["copy"]
        assert path.stat().st_size == item["bytes"]
        assert hashlib.sha256(path.read_bytes()).hexdigest() == item["sha256"], path

    plt.style.use("default")
    plt.rcParams.update(
        {
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.facecolor": "white",
            "text.color": "black",
            "axes.labelcolor": "black",
            "xtick.color": "black",
            "ytick.color": "black",
        }
    )
    annual = pd.read_csv(INPUTS / "annual_valid_measured_days.csv.gz")
    assert set(annual.timestep) == {"daily", "subdaily"}
    for group in ["daily", "subdaily"]:
        figures = ROOT / "figures" / group
        maps = ROOT / "maps" / group
        figures.mkdir(parents=True, exist_ok=True)
        maps.mkdir(parents=True, exist_ok=True)
        frame = pd.read_csv(INPUTS / group / "stations.csv")
        assert set(frame.timestep) == {group}
        assert frame.site_id.is_unique
        subset = annual.loc[annual.timestep == group]
        assert not subset.duplicated(["site_id", "year"]).any()
        assert set(subset.site_id) == set(frame.site_id)
        totals = subset.groupby("site_id").valid_measured_days.sum()
        np.testing.assert_allclose(
            frame.site_id.map(totals), frame.valid_measured_days, rtol=0, atol=0
        )
        np.testing.assert_allclose(
            frame.effective_years, frame.valid_measured_days / 365.25
        )
        distribution(group, annual, figures)
        availability_plots(group, frame, figures)
        extra = period_statistics(group, frame, annual, figures, maps)
        availability_maps(group, frame, maps, extra)
        print(
            group, "figures and maps refreshed for", len(frame), "stations", flush=True
        )

    outlets = pd.read_csv(INPUTS / "delineation/data_availability.csv")
    for group in ["daily", "subdaily", "outlets"]:
        minimum_data_requirements(
            group, annual, outlets, ROOT / "figures/selection_tests"
        )
    for start, end in [(1980, 2019), (1990, 2019), (2000, 2019)]:
        outlet_window_map(outlets, start, end, ROOT / "maps/delineation")
    outlet_window_map(
        outlets, 1980, 2019, ROOT / "maps/delineation", minimum_years=20, strict=False
    )
    outlet_window_map(
        outlets, 1990, 2019, ROOT / "maps/delineation", minimum_years=20, strict=True
    )
    print("Minimum-data selection tests and five outlet maps refreshed", flush=True)


if __name__ == "__main__":
    main()
