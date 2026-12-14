#!/usr/bin/env python3
"""Rebuild the decided v4 daily/subdaily datasets from local source observations.

Generated working files and the rebuilt release are separate from the published
v4. No previous release, previous station table or previous date cache is read.
"""
from pathlib import Path
import argparse, csv, hashlib, json, os, shutil, subprocess, sys

PACKAGE = Path(__file__).resolve().parent
sys.path.insert(0, str(PACKAGE / "src"))
from config import PROJECT_ROOT, SETTINGS, validate_destinations

PROJECT = PROJECT_ROOT
STEPS = [
    ("venezuela", "36_recover_venezuela_daily.py", []),
    ("assess", "assess_sources.py", []),
    ("dga-partition", "import_dga_zip.py", ["partition"]),
    ("dga-normalize", "import_dga_zip.py", ["normalize"]),
    ("dga-sources", "add_dga_archive.py", []),
    ("verify-assessment", "verify_source_assessment.py", []),
    ("daily-duplicates", "12_deduplicate_each_timestep.py", ["daily"]),
    (
        "daily-resolve",
        "12b_resolve_remaining_candidates.py",
        ["daily", "--refresh-baseline"],
    ),
    (
        "daily-decisions",
        "25_apply_review_decisions.py",
        ["daily", "--refresh-baseline"],
    ),
    ("subdaily-duplicates", "12_deduplicate_each_timestep.py", ["subdaily"]),
    (
        "subdaily-resolve",
        "12b_resolve_remaining_candidates.py",
        ["subdaily", "--refresh-baseline"],
    ),
    (
        "subdaily-decisions",
        "25_apply_review_decisions.py",
        ["subdaily", "--refresh-baseline"],
    ),
    ("publish-tables", "13_publish_timestep_tables.py", []),
    ("identifiers", "31_check_station_ids.py", []),
    ("export", "14_export_separate_timeseries.py", []),
    ("delineation", "build_delineation.py", []),
    ("final-release", "publish_release.py", []),
]


def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(4 * 1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def initialize(work):
    work.mkdir(parents=True, exist_ok=True)
    marker = work / "build_configuration.json"
    config = dict(
        package=str(PACKAGE),
        raw_root=os.environ["CAMELS_DATA_ROOT"],
        workspace=str(work),
        output=os.environ["CAMELS_REBUILD_OUTPUT"],
    )
    if marker.exists():
        assert (
            json.loads(marker.read_text()) == config
        ), "Use a fresh workspace for different paths"
    else:
        assert not list(work.iterdir()), "A new workspace must be empty"
        marker.write_text(json.dumps(config, indent=2) + "\n")
    support = PACKAGE / "inputs"
    dest = work / "inputs"
    for name in ["manual_review", "provider_recovery", "policies"]:
        shutil.copytree(support / name, dest / name, dirs_exist_ok=True)
    snapshot = dest / "source_snapshot"
    snapshot.mkdir(parents=True, exist_ok=True)
    shutil.copytree(support / "policies", snapshot / "policies", dirs_exist_ok=True)
    shutil.copy2(
        support / "original_inventory_metadata.jsonl.gz",
        snapshot / "original_inventory_metadata.jsonl.gz",
    )
    # This header is parser configuration, not a previous filtering result.
    (snapshot / "station_inventories").mkdir(exist_ok=True)
    import gzip

    with gzip.open(support / "provider_inventory.csv.gz", "rt", encoding="utf-8") as f:
        header = f.readline()
    (snapshot / "station_inventories/local_datasets_raw_stations.csv").write_text(
        header
    )
    shutil.copytree(
        support / "venezuela_metadata",
        dest / "venezuela_recovery/original_metadata",
        dirs_exist_ok=True,
    )
    for name in [
        "station_country_overrides.json",
        "ina_product_policy.json",
        "dataset_source_policy.json",
    ]:
        shutil.copy2(support / name, dest / name)
    (work / "audit").mkdir(exist_ok=True)


def preflight(raw):
    required = [
        "numpy",
        "pandas",
        "scipy",
        "netCDF4",
        "geopandas",
        "pyogrio",
        "matplotlib",
    ]
    import importlib.util

    missing = [m for m in required if importlib.util.find_spec(m) is None]
    assert not missing, "Install rebuild/requirements.txt; missing: " + ", ".join(
        missing
    )
    assert (raw / "DGA/AM006T0027344.zip").is_file() or (
        raw / "DGA/streamflow/subdaily/AM006T0027344"
    ).is_dir()
    assert (
        raw / "SENAMHI_PERU/historical/inventory/ana_hydrometric_stations.csv"
    ).is_file()
    for p in PACKAGE.rglob("*.py"):
        compile(p.read_text(), str(p), "exec")
    manifest = PACKAGE / "INPUT_MANIFEST.csv"
    if manifest.exists():
        with manifest.open() as f:
            for r in csv.DictReader(f):
                p = PACKAGE / r["path"]
                assert p.is_file() and sha(p) == r["sha256"], p
    subprocess.run(
        [sys.executable, str(PACKAGE / "tests/test_rules.py")],
        check=True,
        env=os.environ,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--raw-root", type=Path, default=SETTINGS["raw_root"]
    )
    p.add_argument("--workspace", type=Path, default=SETTINGS["workspace"])
    p.add_argument("--output", type=Path, default=SETTINGS["release"])
    p.add_argument("--workers", type=int, default=SETTINGS["workers"])
    p.add_argument("--start-at", choices=[s[0] for s in STEPS])
    p.add_argument("--stop-after", choices=[s[0] for s in STEPS])
    p.add_argument(
        "--check",
        action="store_true",
        help="Check code, Python packages and immutable input hashes only",
    )
    a = p.parse_args()
    raw = a.raw_root.expanduser().resolve()
    work = a.workspace.expanduser().resolve()
    output = a.output.expanduser().resolve()
    assert a.workers > 0
    validate_destinations(raw, work, output)
    os.environ.update(
        CAMELS_BUILD_ROOT=str(work),
        CAMELS_DATA_ROOT=str(raw),
        CAMELS_REBUILD_OUTPUT=str(output),
        CAMELS_WORKERS=str(a.workers),
        PYTHONDONTWRITEBYTECODE="1",
        OPENBLAS_NUM_THREADS="1",
        MPLCONFIGDIR=str(work / "matplotlib"),
    )
    # An absolute environment interpreter can inherit GDAL/PROJ settings from
    # another active Conda environment. Use this interpreter's matching data.
    for variable, relative in [
        ("PROJ_DATA", "share/proj"), ("PROJ_LIB", "share/proj"),
        ("GDAL_DATA", "share/gdal"),
    ]:
        location = Path(sys.prefix) / relative
        if location.is_dir():
            os.environ[variable] = str(location)
    os.environ["PYTHONPATH"] = (
        str(PACKAGE / "runtime") + os.pathsep + str(PACKAGE / "src")
    )
    os.environ["CAMELS_FORBIDDEN_FOLDERS"] = json.dumps(
        [
            str(PROJECT / n)
            for n in ["v4", "v3", "plots_v3_standalone", "plots_v3_standalone.zip"]
        ]
    )
    preflight(raw)
    if a.check:
        print("Code and input checks passed; no earlier release is required.")
        return
    initialize(work)
    output.parent.mkdir(parents=True, exist_ok=True)
    steps = STEPS
    if a.start_at:
        steps = steps[next(i for i, s in enumerate(steps) if s[0] == a.start_at) :]
    if a.stop_after:
        steps = steps[
            : next(i for i, s in enumerate(steps) if s[0] == a.stop_after) + 1
        ]
    log = work / "run_log.jsonl"
    for name, script, args in steps:
        flags = [*args]
        if name == "export":
            flags += ["--workers", str(a.workers)]
        print("Running", name, flush=True)
        subprocess.run(
            [sys.executable, str(PACKAGE / "steps" / script), *flags],
            cwd=PROJECT,
            check=True,
            env=os.environ,
        )
        with log.open("a") as f:
            f.write(json.dumps(dict(step=name, passed=True)) + "\n")
    print("Requested rebuild steps passed.", flush=True)


if __name__ == "__main__":
    main()
