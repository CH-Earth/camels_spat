#!/usr/bin/env python3
"""Run the established identity rules independently for each eligible timestep.

The observation loader applies the assessed per-product date mask before KGE.
Original source files, clocks, and products remain unchanged. A daily native
reading is compared across providers only when its product definition agrees;
it is not assumed to be a daily mean.
"""

import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from config import PACKAGE, SUPPORT, WORK, PROJECT_ROOT, RAW_ROOT

from pathlib import Path
import argparse, csv, gzip, hashlib, json, os, shutil, sys

PROJECT = PROJECT_ROOT
V2 = WORK
sys.path.insert(0, str(PACKAGE / "src"))
from release_paths import project_path

SNAPSHOT = V2 / "inputs/source_snapshot"
ROOT = RAW_ROOT
csv.field_size_limit(50000000)


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def save(p, x):
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(x, indent=2, ensure_ascii=False))


def prepare(group):
    base = V2 / "stations" / group
    # Start identities again; previous curator-backed/manual groups are not inputs.
    for old in [
        base / "CAMELS-SPAT-SA-stations.csv",
        base / "work/station_catalogue/review_stations.csv",
        base / "inputs/station_manual_reviews.json",
        base / "audit/manual_review_application_summary.json",
    ]:
        if old.exists():
            old.unlink()
    inputs = base / "inputs"
    inputs.mkdir(parents=True, exist_ok=True)
    for name in [
        "station_duplicate_policy.json",
        "pending_station_rules.json",
        "source_product_policy.json",
        "station_final_selection_policy.json",
        "local_provider_candidate_resolutions.json",
    ]:
        shutil.copy2(SNAPSHOT / "policies" / name, inputs / name)
    duplicate_policy = json.loads(
        (inputs / "station_duplicate_policy.json").read_text()
    )
    duplicate_policy.update(
        source_scope="national_local_only_v1",
        ranking="Valid distinct measured days descending; latest valid date; provider station key; CR2/DGA exact-period tie rule",
    )
    save(inputs / "station_duplicate_policy.json", duplicate_policy)
    save(
        inputs / "local_provider_candidate_resolutions.json",
        dict(
            rule="External-reference resolutions are not used in the national/local-only release",
            resolutions=[],
        ),
    )
    policy = json.loads(
        (SNAPSHOT / "policies/station_availability_policy.json").read_text()
    )
    policy.update(
        source_scope="national_local_only_v1",
        reference_sources_used=False,
        version="independent_timestep_source_availability_v2",
        timestep=group,
        availability_applied_independently_to_each_timestep=True,
        assessment_date="2026-12-03",
    )
    save(inputs / "station_availability_policy.json", policy)
    raw = base / "work/raw_station_tables/support"
    raw.mkdir(parents=True, exist_ok=True)
    shutil.copy2(
        SNAPSHOT / "original_inventory_metadata.jsonl.gz",
        raw / "original_inventory_metadata.jsonl.gz",
    )
    source = V2 / "audit" / f"filtered_sources_{group}.csv"
    rows = list(csv.DictReader(source.open()))
    fields = list(rows[0])
    assert all(
        r["dataset_group"] == "local_datasets"
        and not r["source"].startswith("CAMELS")
        and r["source"] != "GRDC"
        for r in rows
    )
    original_fields = next(
        csv.reader(
            (SNAPSHOT / "station_inventories/local_datasets_raw_stations.csv").open(
                encoding="utf-8-sig"
            )
        )
    )
    json_fields = {
        "coordinate_variants_json",
        "inventory_files_json",
        "source_files_json",
        "metadata_status_variants_json",
    }
    for row in rows:
        for k in original_fields:
            if k not in row:
                row[k] = "[]" if k.endswith("_json") and k in json_fields else ""
        for k in ["coordinate_variants_json", "inventory_files_json"]:
            if not row.get(k):
                row[k] = "[]"
        row["source_quality_counts_json"] = "{}"
        row["quality_row_count_scope"] = (
            "Original combined-snapshot counts are archived in previous_all_timestep_quality_summary_json; this release recomputes screened dates per timestep."
        )
        row.setdefault("physical_station_duplicates_removed", "False")
        jobs = json.loads(row["series_definitions_json"])
        for j in jobs:
            j["original_grain"] = j["grain"]
            j["grain"] = group
            j["native_cadence_classified"] = bool(
                j.get("classify_native")
                or j["original_grain"] == "irregular"
                or (
                    row["source"] == "SENAMHI_PERU"
                    and "hourly_snapshot" in j["product"]
                )
            )
        row["series_definitions_json"] = json.dumps(
            jobs, ensure_ascii=False, separators=(",", ":")
        )
    fields = list(dict.fromkeys(k for r in rows for k in r))
    filtered = base / "work/filtered_station_tables"
    filtered.mkdir(parents=True, exist_ok=True)
    target = filtered / "stations_filtered_before_duplicates.csv"
    with target.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    (filtered / "SHA256SUMS.txt").write_text(sha(target) + "  " + target.name + "\n")
    save(
        filtered / "support/summary.json",
        dict(
            policy=policy,
            retained_source_entries=len(rows),
            assessment_date="2026-12-03",
        ),
    )
    paths = {j["path"] for r in rows for j in json.loads(r["series_definitions_json"])}
    for r in rows:
        for j in json.loads(r["series_definitions_json"]):
            mask = project_path(j["date_group_cache"])
            meta = json.loads(mask.with_suffix(".json").read_text())
            paths.update(
                os.path.relpath(p, ROOT)
                for p in [
                    mask,
                    mask.with_suffix(".json"),
                    project_path(meta["observation_path"]),
                ]
            )
    paths = sorted(paths)
    save(
        filtered / "support/input_manifest.json",
        dict(
            policy=policy,
            inputs=[dict(path=os.path.relpath(source, ROOT), sha256=sha(source))],
            source_files=[
                dict(
                    path=os.path.relpath(project_path(ROOT / p), ROOT),
                    bytes=project_path(ROOT / p).stat().st_size,
                    mtime_ns=project_path(ROOT / p).stat().st_mtime_ns,
                )
                for p in paths
            ],
        ),
    )
    return base


def run(group):
    base = prepare(group)
    os.environ["CAMELS_RELEASE_DIR"] = str(base)
    os.environ["CAMELS_DATA_ROOT"] = str(ROOT)
    sys.path.insert(0, str(PACKAGE / "src/station_pipeline"))
    import numpy as np
    import compare_duplicate_discharge as agreement

    old_load = agreement.load
    old_pairs = agreement.product_pairs

    def load(j, row, nc):
        meta = json.loads(
            (project_path(j["date_group_cache"])).with_suffix(".json").read_text()
        )
        jj = dict(
            j,
            path=os.path.relpath(project_path(meta["observation_path"]), ROOT),
            date_column=meta["date_column"],
            value_column=meta["value_column"],
        )
        if meta["storage_fallback_to_normalized_copy"]:
            jj.pop("format", None)
        d, q = old_load(jj, row, nc)
        with np.load(project_path(j["date_group_cache"]), allow_pickle=False) as z:
            valid = z[j["assigned_timestep"]]
        keep = np.isin(d.astype("datetime64[D]").astype("int32"), valid)
        return d[keep], q[keep]

    def product_pairs(a, b):
        pairs = old_pairs(a, b)
        return [
            (x, y)
            for x, y in pairs
            if not (
                x.get("native_cadence_classified") or y.get("native_cadence_classified")
            )
            or (
                x.get("native_cadence_classified") == y.get("native_cadence_classified")
                and (
                    x["product"] == y["product"]
                    or (
                        "instantaneous" in x["product"]
                        and "instantaneous" in y["product"]
                    )
                )
            )
        ]

    agreement.load = load
    agreement.product_pairs = product_pairs
    agreement.VERSION = "aligned_value_agreement_kge2009_timestep_mask_v3"
    import deduplicate_filtered_stations as engine

    sys.argv = [sys.argv[0]]
    engine.main()
    p = base / "work/station_catalogue/support/summary.json"
    s = json.loads(p.read_text())
    s.update(
        timestep=group,
        no_timestep_station_split=False,
        availability_applied_independently_to_each_timestep=True,
        product_date_masks_applied_before_kge=True,
    )
    save(p, s)
    sums = base / "work/station_catalogue/SHA256SUMS.txt"
    names = [line.split("  ", 1)[1] for line in sums.read_text().splitlines()]
    sums.write_text(
        "".join(sha(sums.parent / name) + "  " + name + "\n" for name in names)
    )
    print(
        group,
        "completed",
        s["station_identities"],
        "identities",
        s["review_source_pairs"],
        "review pairs",
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("timestep", choices=["daily", "subdaily"])
    args = parser.parse_args()
    run(args.timestep)
