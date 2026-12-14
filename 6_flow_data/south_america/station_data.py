"""Store curated discharge products in the original per-station working layout.

CSV and date-mask bytes are copied and verified, without resampling or combining
products. The separately validated release remains unchanged.
"""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict
from datetime import datetime, timezone
import argparse
import hashlib
import json
import shutil
import tempfile

from metadata import build_tables, index, read, safe_id, validate_output, write_csv
from config import SETTINGS


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def source_file(release, group, value):
    base = release / group
    path = (base / value).resolve()
    if not path.is_relative_to(base) or not path.is_file():
        raise ValueError(f"Product path is missing or outside its source catalogue: {value}")
    return path


def stage_station_data(release, output, workers=2):
    """Copy every indexed product to its canonical outlet and link both indexes."""
    release, output = validate_output(release, output)
    if workers < 1:
        raise ValueError("workers must be positive")
    metadata_path = output / "camels_spat_metadata.csv"
    products_path = output / "discharge_products.csv"
    if not metadata_path.is_file() or not products_path.is_file():
        raise FileNotFoundError("Run the metadata command before organizing station observations")
    stations, _, products = build_tables(release)
    expected_ids = {row["site_id"] for row in stations}
    actual = index(read(metadata_path), "site_id")
    if set(actual) != expected_ids:
        raise ValueError("Master metadata and source release do not contain the same outlets")
    global_rows = read(products_path)
    original_keys = {(p["timestep"], p["product_id"]) for p in products}
    source_rows = {(p["timestep"], p["product_id"]): p for p in products}
    global_keys = {(p["timestep"], p["product_id"]) for p in global_rows}
    if global_keys != original_keys or len(global_rows) != len(products):
        raise ValueError("Master product index differs from the source release")
    plan, local_indexes, working_paths = [], defaultdict(list), {}
    for product in products:
        oid = safe_id(product["outlet_site_id"])
        pid = safe_id(product["product_id"])
        group = product["timestep"]
        directory = output / "basin_data" / oid / "observations"
        if directory.resolve() != directory:
            raise ValueError(f"Station directory must not be a symbolic link: {directory}")
        stem = f"{oid}_{group}_{pid}"
        data = directory / (stem + ".csv.gz")
        mask = directory / (stem + ".valid_dates.npz")
        for key, target, checksum in [
            ("data_path", data, "data_sha256"),
            ("valid_dates_path", mask, "valid_dates_sha256"),
        ]:
            source = source_file(release, group, product[key])
            expected = product[checksum]
            plan.append((source, target, expected))
        local = dict(product)
        local.update(
            source_data_path=f"{group}/{product['data_path']}",
            source_valid_dates_path=f"{group}/{product['valid_dates_path']}",
            data_path=data.name, valid_dates_path=mask.name,
        )
        local_indexes[oid].append(local)
        working_paths[group, pid] = (oid, str(data.relative_to(output)), str(mask.relative_to(output)))
    if len({target for _, target, _ in plan}) != len(plan):
        raise ValueError("Two products would write the same working file")
    if set(local_indexes) != expected_ids:
        raise ValueError("Every outlet must have at least one indexed discharge product")
    for oid, rows in local_indexes.items():
        path = output / "basin_data" / oid / "observations/discharge_products.csv"
        if path.exists() and read(path) != rows:
            raise FileExistsError(f"Existing station product index differs; left untouched: {path}")
    for row in global_rows:
        original = source_rows[row["timestep"], row["product_id"]]
        if any(row.get(key) != value for key, value in original.items()):
            raise ValueError("Master product metadata differs from the source release")
        oid, data, mask = working_paths[row["timestep"], row["product_id"]]
        if row["outlet_site_id"] != oid:
            raise ValueError("Master product index has a different outlet assignment")
        row.update(working_data_path=data, working_valid_dates_path=mask)

    # Check all existing destinations and source checksums before copying.
    def inspect(item):
        source, target, expected = item
        if sha(source) != expected:
            raise ValueError(f"Source checksum mismatch: {source}")
        if target.exists():
            if target.is_symlink() or not target.is_file() or sha(target) != expected:
                raise FileExistsError(f"Existing working file differs; left untouched: {target}")
            return False
        return True

    with ThreadPoolExecutor(max_workers=workers) as pool:
        needs_copy = list(pool.map(inspect, plan))
    needed = sum(source.stat().st_size for (source, _, _), needed in zip(plan, needs_copy) if needed)
    if needed > shutil.disk_usage(output).free:
        raise OSError(f"Insufficient disk space for {needed:,} bytes of station observations")
    print(f"Verified sources; organizing {len(products)} products into {len(stations)} station folders", flush=True)

    def copy(item):
        source, target, expected = item
        target.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(dir=target.parent, suffix=".part", delete=False) as handle:
            temporary = Path(handle.name)
        try:
            shutil.copyfile(source, temporary)
            if sha(temporary) != expected:
                raise ValueError(f"Copied file checksum mismatch: {target}")
            if target.exists():
                raise FileExistsError(f"Working file appeared during copying: {target}")
            temporary.replace(target)
        finally:
            temporary.unlink(missing_ok=True)

    pending = [item for item, needed in zip(plan, needs_copy) if needed]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for done, _ in enumerate(pool.map(copy, pending), 1):
            if done % 4000 == 0 or done == len(pending):
                print(f"Copied and verified working files {done}/{len(pending)}", flush=True)
    for oid, rows in local_indexes.items():
        write_csv(output / "basin_data" / oid / "observations/discharge_products.csv", rows)
    write_csv(products_path, global_rows)
    report = {
        "source_release": str(release),
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "layout": "basin_data/<site_id>/observations/",
        "stations": len(stations), "products": len(products),
        "copied_files": len(pending), "reused_files": len(plan) - len(pending),
        "verified_data_and_mask_files": len(plan), "copied_bytes": needed,
        "products_combined": False, "timestamps_or_values_changed": False,
        "source_catalogues_sha256": {
            f"{group}/products.csv": sha(release / group / "products.csv")
            for group in ["daily", "subdaily"]
        },
    }
    path = output / "station_data_provenance.json"
    temporary = path.with_suffix(".json.tmp")
    temporary.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    temporary.replace(path)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release", type=Path, default=SETTINGS["release"])
    parser.add_argument("--output", type=Path, default=SETTINGS["metadata_root"])
    parser.add_argument("--workers", type=int, default=SETTINGS["workers"])
    args = parser.parse_args()
    print(json.dumps(stage_station_data(args.release, args.output, args.workers), indent=2))


if __name__ == "__main__":
    main()
