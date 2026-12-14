#!/usr/bin/env python3
"""Verify the final v4 release without reading v3 or raw provider folders.

Run from any directory with NumPy and pandas installed. Discharge and quality
mask hashes, chosen identities, availability, source decisions, outlet links,
plot inputs and selection thresholds are checked against the release manifest.
"""
from pathlib import Path
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import calendar, csv, gzip, hashlib, json, math
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
EXPECTED = {
    "version": "v4",
    "release_date": "2026-12-07",
    "source_assessment_date": "2026-12-03",
    "source_release_manifest_sha256": "9f5d7af314976ea58591d2a8534cf594bac08dd13a7f30f658e59a559513fd39",
    "counts": {"daily": 7166, "subdaily": 4074, "unique_outlets": 8574},
    "station_columns": {"daily": 55, "subdaily": 55},
    "source_membership_fingerprints": {
        "daily": "428a70dea943b9e145cc8cc88ac050598f0fa4ef3483097aaa6398e40756d1ec",
        "subdaily": "8d4e70b2b24a1813211567ee6a7a28e99e721a760685dc63c481e5f947b3ae31",
    },
    "manual_decisions": [
        {
            "timestep": "daily",
            "left": ["HIDROWEB", "73500080"],
            "right": ["ONS", "R_RIUHMO"],
            "decision": "keep_separate",
            "main": ["", ""],
        },
        {
            "timestep": "daily",
            "left": ["HIDROWEB", "51490000"],
            "right": ["ONS", "R_PGUCV"],
            "decision": "merge",
            "main": ["ONS", "R_PGUCV"],
        },
        {
            "timestep": "daily",
            "left": ["HIDROWEB", "58099000"],
            "right": ["ONS", "R_PBSTAB"],
            "decision": "keep_separate",
            "main": ["", ""],
        },
        {
            "timestep": "daily",
            "left": ["CR2", "08333003"],
            "right": ["DGA", "08333003"],
            "decision": "merge",
            "main": ["CR2", "08333003"],
        },
        {
            "timestep": "daily",
            "left": ["HIDROWEB", "61065001"],
            "right": ["ONS", "R_GRITUT"],
            "decision": "keep_separate",
            "main": ["", ""],
        },
        {
            "timestep": "daily",
            "left": ["HIDROWEB", "73200000"],
            "right": ["ONS", "R_RIITÁ"],
            "decision": "merge",
            "main": ["ONS", "R_RIITÁ"],
        },
        {
            "timestep": "daily",
            "left": ["HIDROWEB", "58097000"],
            "right": ["ONS", "R_PBSTAB"],
            "decision": "keep_separate",
            "main": ["", ""],
        },
        {
            "timestep": "daily",
            "left": ["ANA_PERU", "392"],
            "right": ["SENAMHI_PERU", "203501"],
            "decision": "merge",
            "main": ["ANA_PERU", "392"],
        },
        {
            "timestep": "daily",
            "left": ["HIDROWEB", "54950000"],
            "right": ["ONS", "R_JEUITP"],
            "decision": "keep_separate",
            "main": ["", ""],
        },
        {
            "timestep": "daily",
            "left": ["ANA_PERU", "1881"],
            "right": ["ONS", "F_15299999"],
            "decision": "merge",
            "main": ["ANA_PERU", "1881"],
        },
        {
            "timestep": "daily",
            "left": ["HIDROWEB", "86460000"],
            "right": ["ONS", "R_JIUHMC"],
            "decision": "keep_separate",
            "main": ["", ""],
        },
        {
            "timestep": "daily",
            "left": ["INA", "9"],
            "right": ["SNIH", "13446"],
            "decision": "keep_separate",
            "main": ["", ""],
        },
        {
            "timestep": "daily",
            "left": ["INA", "67"],
            "right": ["SNIH", "13857"],
            "decision": "keep_separate",
            "main": ["", ""],
        },
        {
            "timestep": "daily",
            "left": ["HIDROWEB", "64725000"],
            "right": ["ONS", "F_64725000"],
            "decision": "merge",
            "main": ["HIDROWEB", "64725000"],
        },
        {
            "timestep": "daily",
            "left": ["INA", "19"],
            "right": ["SNIH", "13805"],
            "decision": "merge",
            "main": ["SNIH", "13805"],
        },
        {
            "timestep": "daily",
            "left": ["HIDROWEB", "58630001"],
            "right": ["ONS", "R_PBANTA"],
            "decision": "keep_separate",
            "main": ["", ""],
        },
        {
            "timestep": "daily",
            "left": ["HIDROWEB", "29700000"],
            "right": ["ONS", "R_TOTUCU"],
            "decision": "keep_separate",
            "main": ["", ""],
        },
        {
            "timestep": "daily",
            "left": ["INA", "79"],
            "right": ["SNIH", "13061"],
            "decision": "keep_separate",
            "main": ["", ""],
        },
        {
            "timestep": "daily",
            "left": ["HIDROWEB", "58630002"],
            "right": ["ONS", "R_PBANTA"],
            "decision": "keep_separate",
            "main": ["", ""],
        },
        {
            "timestep": "daily",
            "left": ["HIDROWEB", "75550000"],
            "right": ["INA", "67"],
            "decision": "keep_separate",
            "main": ["", ""],
        },
        {
            "timestep": "daily",
            "left": ["HIDROWEB", "75550000"],
            "right": ["SNIH", "13857"],
            "decision": "keep_separate",
            "main": ["", ""],
        },
        {
            "timestep": "daily",
            "left": ["ANA_PERU", "748"],
            "right": ["SENAMHI_PERU", "47E0F2D4"],
            "decision": "merge",
            "main": ["ANA_PERU", "748"],
        },
        {
            "timestep": "subdaily",
            "left": ["HIDROWEB", "75550000"],
            "right": ["INA", "67"],
            "decision": "keep_separate",
            "main": ["", ""],
        },
    ],
    "selected_products": {
        "daily": [
            ["AR_13805", "ae8701e47a6cbf946cf147e5"],
            ["BR_64725000", "efe0d1cc8413b1d2730ea490"],
            ["BR_R_PGUCV", "595d9f53fffecc36cfdd1598"],
            ["BR_R_RIITÁ", "e27a9dcb716f231f8da14869"],
            ["CL_08333003", "66d58a5f72135898c6c5bfc2"],
            ["PE_1881", "7040008ddf93f1616e8c863d"],
            ["PE_392", "48cad5be07c36b4dcb835358"],
            ["PE_748", "94635b0220242e51691e0795"],
        ],
        "subdaily": [],
    },
    "products": {"daily": 10150, "subdaily": 4305},
    "selection_counts": {"1980_2019_at_least_20": 2996, "1990_2019_more_than_20": 2692},
    "v3_unchanged": True,
    "basic_outlet_semantic_sha256": "484278830b06aa80dbd6b4dd406a7b14e61d09405e292f90106ad414b3fc63b1",
}
csv.field_size_limit(50_000_000)


def read(p):
    op = gzip.open if p.suffix == ".gz" else open
    with op(p, "rt", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(4 * 1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def canonical(value):
    return json.dumps(value, ensure_ascii=False, separators=(",", ":"), allow_nan=False)


def fingerprint(rows):
    return hashlib.sha256(canonical(sorted(rows)).encode()).hexdigest()


def true(value):
    return str(value).lower() == "true"


def empty_number(value):
    return None if value == "" else float(value)


def local(value, base=ROOT):
    p = (base / value).resolve()
    assert p.is_relative_to(ROOT), f"External dependency: {value}"
    assert p.is_file() and not (base / value).is_symlink(), value
    return p


def check_stats(row, d):
    assert np.array_equal(d, np.unique(d)) and len(d) > 0
    dt = d.astype("datetime64[D]")
    years = dt.astype("datetime64[Y]").astype(int) + 1970
    ys, ns = np.unique(years, return_counts=True)
    assert len(d) == int(row["valid_measured_days"])
    assert str(dt[0]) == row["start_date"] and str(dt[-1]) == row["end_date"]
    assert int(ys[0]) == int(row["start_year"]) and int(ys[-1]) == int(row["end_year"])
    assert dt.min() >= np.datetime64("1800-01-01") and dt.max() <= np.datetime64(
        "2026-12-03"
    )
    assert math.isclose(len(d) / 365.25, float(row["effective_years"]), abs_tol=1e-10)
    span = int(d[-1] - d[0]) + 1
    assert math.isclose(span / 365.25, float(row["record_span_years"]), abs_tol=1e-10)
    assert math.isclose(
        100 * len(d) / span, float(row["valid_coverage_pct"]), abs_tol=1e-9
    )
    assert len(ys) == int(row["years_with_data"])
    assert (int(np.diff(d).max()) - 1 if len(d) > 1 else 0) == int(
        row["longest_internal_gap_days"]
    )
    nmodern = int((dt >= np.datetime64("1980-01-01")).sum())
    assert nmodern == int(row["valid_measured_days_from_1980"])
    assert bool((years == 2026).any()) == true(row["has_data_in_2026"])
    if nmodern:
        assert nmodern >= 366, (row["site_id"], "Modern availability")
    else:
        # A best window starts on a measurement date or the final allowed
        # start (1970-01-01), so all relevant calendar windows are evaluated.
        laststart = int(np.datetime64("1970-01-01").astype(int))
        a = np.unique(np.r_[d[d <= laststart], laststart])
        end = (
            (pd.to_datetime(a.astype("datetime64[D]")) + pd.DateOffset(years=10))
            .to_numpy(dtype="datetime64[D]")
            .astype(int)
        )
        counts = np.searchsorted(d, end) - np.searchsorted(d, a)
        assert counts.max() >= 1827, (row["site_id"], "Historical availability")
    length = np.array([366 if calendar.isleap(int(y)) else 365 for y in ys])
    for pct in [10, 20, 80, 90, 95, 100]:
        expected = int((100 * ns / length >= pct).sum())
        key = "years_100pct" if pct == 100 else f"years_ge_{pct}pct"
        assert expected == int(row[key]), (row["site_id"], key)
    consecutive = ys[100 * ns / length >= 90]
    best = run = 0
    prior = None
    for y in consecutive:
        run = run + 1 if prior == y - 1 else 1
        best = max(best, run)
        prior = y
    assert best == int(row["longest_run_ge_90pct_years"])


def main():
    manifest = read(ROOT / "MANIFEST.csv")
    actual = {
        str(p.relative_to(ROOT))
        for p in ROOT.rglob("*")
        if p.is_file()
        and p.name not in {".DS_Store", ".BUILDING"}
        and "__pycache__" not in p.parts
    }
    assert actual == {r["path"] for r in manifest} | {
        "MANIFEST.csv",
        "validation_report.json",
    }, "Unexpected or missing release files"

    def verify(item):
        p = local(item["path"])
        assert (
            p.stat().st_size == int(item["bytes"]) and sha(p) == item["sha256"]
        ), item["path"]

    with ThreadPoolExecutor(max_workers=4) as ex:
        list(ex.map(verify, manifest))
    print("All manifest file hashes passed", flush=True)
    stations = {}
    products = {}
    memberships = {}
    source_days = {}
    outlet_days = defaultdict(list)
    sample_checks = []
    mixed = read(ROOT / "delineation/station_metadata.csv")
    mixed_by_id = {r["site_id"]: r for r in mixed}
    cross = read(ROOT / "delineation/station_crosswalk.csv")
    crossmap = {(r["timestep"], r["site_id"]): r["delineation_site_id"] for r in cross}
    assert len(crossmap) == len(cross) == 11240
    for g in ["daily", "subdaily"]:
        rows = read(ROOT / g / "stations.csv")
        stations[g] = {r["site_id"]: r for r in rows}
        assert len(rows) == len(stations[g]) == EXPECTED["counts"][g]
        assert len(rows[0]) == 55 and len(rows[0]) == EXPECTED["station_columns"][g]
        assert not any(
            k.startswith(
                ("review_", "selection_", "previous_", "candidate_", "main_metadata_")
            )
            for k in rows[0]
        )
        members = {}
        semantics = []
        for row in rows:
            assert (
                math.isfinite(float(row["latitude"]))
                and abs(float(row["latitude"])) <= 90
            )
            assert (
                math.isfinite(float(row["longitude"]))
                and abs(float(row["longitude"])) <= 180
            )
            snapshots = [
                dict(
                    source=row["main_source"],
                    source_station_id=row["source_station_id"],
                )
            ] + json.loads(row["absorbed_metadata_json"])
            assert len({m["source"] for m in snapshots}) == len(
                snapshots
            ), "Same-provider entries merged"
            kk = []
            for m in snapshots:
                assert m["source"] not in {"GRDC"} and not m["source"].startswith(
                    "CAMELS"
                )
                key = (m["source"], m["source_station_id"])
                assert key not in members
                members[key] = row["site_id"]
                kk.append(key)
            semantics.append(
                [
                    row["site_id"],
                    row["main_source"],
                    row["source_station_id"],
                    sorted(kk),
                ]
            )
            assert set(json.loads(row["coordinate_alternatives_json"])[0]) <= {
                "source",
                "source_station_id",
                "latitude",
                "longitude",
                "reported_variants",
                "other_reported_positions",
            }
        assert (
            fingerprint(semantics) == EXPECTED["source_membership_fingerprints"][g]
        ), "A decided identity or main source changed"
        memberships[g] = members
        pp = read(ROOT / g / "products.csv")
        products[g] = pp
        assert len(pp) == EXPECTED["products"][g] and len(
            {x["product_id"] for x in pp}
        ) == len(pp)
        source_days[g] = defaultdict(list)
        samples = {}
        datafiles = set()
        maskfiles = set()
        for p in pp:
            sid = p["site_id"]
            row = stations[g][sid]
            key = (p["source"], p["source_station_id"])
            assert members[key] == sid
            ismain = key == (row["main_source"], row["source_station_id"])
            assert ismain == (p["source_role"] == "main")
            qpath = local(p["data_path"], ROOT / g)
            mask = local(p["valid_dates_path"], ROOT / g)
            assert (
                sha(qpath) == p["data_sha256"] and sha(mask) == p["valid_dates_sha256"]
            )
            datafiles.add(qpath)
            maskfiles.add(mask)
            with np.load(mask, allow_pickle=False) as z:
                d = z["valid_dates"]
            assert len(d) == int(p["valid_measured_days"]) and np.array_equal(
                d, np.unique(d)
            )
            if ismain:
                source_days[g][sid].append(d)
            oid = crossmap[g, sid]
            outlet = mixed_by_id[oid]
            if key == (outlet["main_source"], outlet["source_station_id"]):
                outlet_days[oid].append(d)
            category = p["source"], p["aggregation"], p["flow_type"]
            if category not in samples or int(p["row_count"]) < int(
                samples[category]["row_count"]
            ):
                samples[category] = p
        assert datafiles == set((ROOT / g / "timeseries").rglob("*.csv.gz"))
        assert maskfiles == set((ROOT / g / "timeseries").rglob("*.npz"))
        assert {p["site_id"] for p in pp} == stations[g].keys()
        assert (
            sorted(
                [p["site_id"], p["product_id"]]
                for p in pp
                if true(p["selected_by_user"])
            )
            == EXPECTED["selected_products"][g]
        )
        for sid, parts in source_days[g].items():
            source_days[g][sid] = np.unique(np.concatenate(parts))
            check_stats(stations[g][sid], source_days[g][sid])
        for category, p in sorted(samples.items()):
            frame = pd.read_csv(
                local(p["data_path"], ROOT / g), dtype=str, keep_default_na=False
            )
            assert {"timestamp", "discharge_m3_s"} <= set(frame)
            t = pd.to_datetime(
                frame.timestamp.str[:10], format="ISO8601", errors="coerce"
            ).to_numpy(dtype="datetime64[D]")
            q = pd.to_numeric(frame.discharge_m3_s, errors="coerce").to_numpy(float)
            good = np.isfinite(q) & ~np.isnat(t)
            if true(p["nonnegative_only"]):
                good &= q >= 0
            for fill in json.loads(p["missing_values_json"]):
                good &= q != float(fill)
            for flag in {
                "quality_flag",
                "libelle_qualification",
                "libelle_qualification_obs",
                "before_station_start_source",
                "before_station_start_month_source",
            } & set(frame):
                if flag.startswith("before_"):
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
            if "is_valid_numeric_q" in frame:
                good &= frame.is_valid_numeric_q.str.lower().eq("true").to_numpy()
            actual = np.unique(t[good].astype("int32"))
            with np.load(
                local(p["valid_dates_path"], ROOT / g), allow_pickle=False
            ) as z:
                expected = z["valid_dates"]
            assert np.isin(expected, actual).all(), (
                g,
                p["product_id"],
                "Mask not backed by numeric observations",
            )
            sample_checks.append(
                dict(
                    dataset=g,
                    source=category[0],
                    aggregation=category[1],
                    flow_type=category[2],
                    product_id=p["product_id"],
                    valid_days=len(expected),
                )
            )
        print(
            g,
            len(rows),
            "station identities and actual-date availability checked",
            flush=True,
        )
    for d in EXPECTED["manual_decisions"]:
        g = d["timestep"]
        a = memberships[g][tuple(d["left"])]
        b = memberships[g][tuple(d["right"])]
        if d["decision"] == "keep_separate":
            assert a != b
        else:
            assert (
                a == b
                and [stations[g][a]["main_source"], stations[g][a]["source_station_id"]]
                == d["main"]
            )
    basic = read(ROOT / "delineation/stations.csv")
    by_id = {r["site_id"]: r for r in basic}
    fields = [
        "site_id",
        "latitude",
        "longitude",
        "name",
        "country",
        "main_source",
        "drainage_area_km2",
    ]
    assert len(basic) == len(by_id) == 8574 and list(basic[0]) == fields
    assert (
        fingerprint([[r[k] for k in fields] for r in basic])
        == EXPECTED["basic_outlet_semantic_sha256"]
    )
    assert set(outlet_days) == set(by_id) == set(mixed_by_id)
    selected_cross = Counter()
    coverage = {}
    metadata = defaultdict(list)
    for r in cross:
        g = r["timestep"]
        s = stations[g][r["site_id"]]
        out = by_id[r["delineation_site_id"]]
        metadata[r["delineation_site_id"]].append((g, s))
        if true(r["metadata_selected"]):
            selected_cross[out["site_id"]] += 1
            for k in ["name", "country", "main_source"]:
                assert s[k] == out[k]
            for k in ["latitude", "longitude", "drainage_area_km2"]:
                assert empty_number(s[k]) == empty_number(out[k])
    assert all(n == 1 for n in selected_cross.values()) and len(selected_cross) == len(
        basic
    )
    for oid, rr in mixed_by_id.items():
        assert {r["timestep"] for r in json.loads(rr["all_source_metadata_json"])} == {
            g for g, s in metadata[oid]
        }
        for g, s in metadata[oid]:
            assert rr[g + "_station_id"] == s["site_id"]
    availability = read(ROOT / "delineation/data_availability.csv")
    assert len(availability) == 8574
    for r in availability:
        days = np.unique(np.concatenate(outlet_days[r["site_id"]]))
        for start, end in [(1980, 2019), (1990, 2019), (2000, 2019)]:
            n = int(
                (
                    (days >= int(np.datetime64(f"{start}-01-01").astype(int)))
                    & (days < int(np.datetime64(f"{end+1}-01-01").astype(int)))
                ).sum()
            )
            assert n == int(r[f"valid_days_{start}_{end}"])
            assert math.isclose(
                n / 365.25, float(r[f"effective_years_{start}_{end}"]), abs_tol=1e-10
            )
        coverage[r["site_id"]] = r
    for label, nreq in [
        ("1980_2019_at_least_20", 7305),
        ("1990_2019_more_than_20", 7306),
    ]:
        period = label[:9]
        keep = {
            sid for sid, r in coverage.items() if int(r["valid_days_" + period]) >= nreq
        }
        selected = read(ROOT / "delineation" / ("stations_" + label + ".csv"))
        assert (
            len(selected) == EXPECTED["selection_counts"][label]
            and {r["site_id"] for r in selected} == keep
        )
        assert all(r == by_id[r["site_id"]] for r in selected)
    plots = ROOT / "plots_v4_standalone"
    provenance = json.loads((plots / "input_provenance.json").read_text())
    assert len(provenance["input_files"]) == 5
    for item in provenance["input_files"]:
        p = local(item["copy"], plots)
        assert p.stat().st_size == item["bytes"] and sha(p) == item["sha256"]
    annual = read(plots / "inputs/annual_valid_measured_days.csv.gz")
    ann = {}
    byyear = {}
    for r in annual:
        k = (r["timestep"], r["site_id"], int(r["year"]))
        assert k not in ann
        ann[k] = int(r["valid_measured_days"])
    for g, ss in source_days.items():
        for sid, d in ss.items():
            ys, ns = np.unique(
                d.astype("datetime64[D]").astype("datetime64[Y]").astype(int) + 1970,
                return_counts=True,
            )
            for y, n in zip(ys, ns):
                byyear[g, sid, int(y)] = int(n)
    assert ann == byyear
    for g in ["daily", "subdaily"]:
        pp = read(plots / "inputs" / g / "stations.csv")
        assert {r["site_id"] for r in pp} == stations[g].keys()
        for r in pp:
            assert (
                r["valid_measured_days"]
                == stations[g][r["site_id"]]["valid_measured_days"]
            )
    assert read(plots / "inputs/delineation/data_availability.csv") == availability
    images = list((plots / "figures").rglob("*.png")) + list(
        (plots / "maps").rglob("*.png")
    )
    assert len(images) == 64, len(images)
    assert len(list(plots.glob("*.json"))) == 1
    # The supplied GDW technical PDF is source documentation; generated plot PDFs remain excluded.
    allowed_source_pdfs = {"dams/GDW_TechDoc_v1_0.pdf"}
    assert all(str(p.relative_to(ROOT)) in allowed_source_pdfs for p in ROOT.rglob("*.pdf"))
    banned = {
        "work",
        "audit",
        "review",
        "source_snapshot",
        "v2_baseline",
        "manual_review",
        "scripts",
        "src",
        "__pycache__",
    }
    assert not any(
        p.is_dir() and p.name in banned
        for p in ROOT.rglob("*")
        if "rebuild" not in p.relative_to(ROOT).parts
    ), "Intermediate folder in final release"
    counts = read(ROOT / "station_counts.csv")
    computed = defaultdict(dict)
    for g, r in stations.items():
        for c, n in Counter(x["country"] for x in r.values()).items():
            computed[c][g] = n
    for c, n in Counter(r["country"] for r in basic).items():
        computed[c]["unique_outlets"] = n
    assert {
        r["country"]: {k: int(r[k]) for k in ["daily", "subdaily", "unique_outlets"]}
        for r in counts
    } == {
        c: {k: v.get(k, 0) for k in ["daily", "subdaily", "unique_outlets"]}
        for c, v in computed.items()
    }
    report = dict(
        passed=True,
        release="v4",
        release_date="2026-12-07",
        observation_assessment_date="2026-12-03",
        station_counts=EXPECTED["counts"],
        products=EXPECTED["products"],
        station_columns=EXPECTED["station_columns"],
        verified_manifest_files=len(manifest),
        all_discharge_and_date_mask_hashes_verified=True,
        all_decided_station_identities_and_main_sources_preserved=True,
        manual_decisions_preserved=len(EXPECTED["manual_decisions"]),
        explicit_product_choices_preserved=sum(
            len(v) for v in EXPECTED["selected_products"].values()
        ),
        main_source_availability_and_completeness_recomputed=True,
        original_main_coordinates_and_reported_areas_preserved=True,
        outlet_crosswalk_rows=len(cross),
        outlet_selection_counts=EXPECTED["selection_counts"],
        standalone_inputs_match_recomputed_counts=True,
        individual_PNG_figures_and_maps=64,
        no_intermediate_workflow_folders=True,
        no_external_project_folder_required=True,
        source_release_manifest_sha256=EXPECTED["source_release_manifest_sha256"],
        actual_numeric_observation_sample_checks=sample_checks,
    )
    (ROOT / "validation_report.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n"
    )
    print(
        json.dumps(
            {
                k: v
                for k, v in report.items()
                if k != "actual_numeric_observation_sample_checks"
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
