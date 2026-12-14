"""Working observation files must preserve product identity and source bytes."""
from pathlib import Path
from unittest.mock import patch
import csv
import gzip
import hashlib
import json
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "6_flow_data/south_america"))
from metadata import create_metadata, read
from station_data import stage_station_data


def write(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def fixture(root):
    write(root / "delineation/stations.csv", [dict(site_id="CL_001", latitude=-35, longitude=-71, name="River", country="Chile", main_source="CR2", drainage_area_km2=123)])
    write(root / "delineation/station_crosswalk.csv", [dict(timestep=g, site_id=s, delineation_site_id="CL_001") for g, s in [("daily", "CL_001"), ("subdaily", "CL_DGA_001")]])
    for group, sid, provider in [("daily", "CL_001", "CR2"), ("subdaily", "CL_DGA_001", "DGA")]:
        write(root / group / "stations.csv", [dict(site_id=sid, source_station_id="001", main_source=provider, valid_measured_days=366, start_date="2000-01-01", end_date="2001-01-01")])
        rows = []
        for i in range(2):
            path = root / group / f"timeseries/product{i}.csv.gz"
            path.parent.mkdir(parents=True, exist_ok=True)
            with gzip.open(path, "wt") as handle:
                handle.write(f"timestamp,discharge_m3_s,quality\n2000-01-01,{i},original\n")
            mask = path.with_suffix(".valid_dates.npz")
            mask.write_bytes(b"unchanged source quality companion")
            rows.append(dict(
                product_id=f"product{i}", site_id=sid, source=provider,
                source_role="main" if i == 0 else "absorbed", selected_by_user="False",
                aggregation="unspecified", flow_type="river_discharge",
                data_path=str(path.relative_to(root / group)), valid_dates_path=str(mask.relative_to(root / group)),
                data_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                valid_dates_sha256=hashlib.sha256(mask.read_bytes()).hexdigest(),
            ))
        write(root / group / "products.csv", rows)


class StationDataChecks(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.base = Path(self.temporary.name).resolve()
        self.release = self.base / "release"
        self.output = self.base / "working"
        fixture(self.release)
        create_metadata(self.release, self.output)

    def test_station_layout_preserves_all_products_and_bytes(self):
        before = {str(p): p.read_bytes() for p in self.release.rglob("*") if p.is_file()}
        report = stage_station_data(self.release, self.output)
        directory = self.output / "basin_data/CL_001/observations"
        rows = read(directory / "discharge_products.csv")
        self.assertEqual(report["stations"], 1)
        self.assertEqual(report["products"], 4)
        self.assertEqual(report["verified_data_and_mask_files"], 8)
        self.assertEqual(len(rows), 4)
        self.assertEqual({r["source_role"] for r in rows}, {"main", "absorbed"})
        self.assertEqual(len({r["data_path"] for r in rows}), 4)
        for row in rows:
            self.assertEqual((directory / row["data_path"]).read_bytes(), (self.release / row["source_data_path"]).read_bytes())
            self.assertEqual((directory / row["valid_dates_path"]).read_bytes(), (self.release / row["source_valid_dates_path"]).read_bytes())
        self.assertFalse((self.output / "basin_data/CL_DGA_001").exists())
        self.assertEqual(before, {str(p): p.read_bytes() for p in self.release.rglob("*") if p.is_file()})
        for row in read(self.output / "discharge_products.csv"):
            self.assertTrue((self.output / row["working_data_path"]).is_file())

    def test_rerun_reuses_identical_files(self):
        stage_station_data(self.release, self.output)
        path = next((self.output / "basin_data").rglob("*.csv.gz"))
        before = path.stat().st_mtime_ns
        report = stage_station_data(self.release, self.output)
        self.assertEqual(report["copied_files"], 0)
        self.assertEqual(report["reused_files"], 8)
        self.assertEqual(path.stat().st_mtime_ns, before)

    def test_modified_working_file_is_not_overwritten(self):
        stage_station_data(self.release, self.output)
        path = next((self.output / "basin_data").rglob("*.csv.gz"))
        path.write_bytes(b"user change")
        with self.assertRaises(FileExistsError):
            stage_station_data(self.release, self.output)
        self.assertEqual(path.read_bytes(), b"user change")

    def test_corrupt_source_stops_before_creating_station_folders(self):
        path = next(self.release.rglob("*.csv.gz"))
        path.write_bytes(b"changed source")
        with self.assertRaisesRegex(ValueError, "Source checksum"):
            stage_station_data(self.release, self.output)
        self.assertFalse((self.output / "basin_data").exists())

    def test_insufficient_space_stops_before_copying(self):
        with patch("station_data.shutil.disk_usage", return_value=type("Space", (), {"free": 0})()):
            with self.assertRaisesRegex(OSError, "disk space"):
                stage_station_data(self.release, self.output)
        self.assertFalse((self.output / "basin_data").exists())

    def test_master_station_mismatch_stops_before_copying(self):
        rows = read(self.output / "camels_spat_metadata.csv")
        rows[0]["site_id"] = "CL_OTHER"
        write(self.output / "camels_spat_metadata.csv", rows)
        with self.assertRaisesRegex(ValueError, "same outlets"):
            stage_station_data(self.release, self.output)
        self.assertFalse((self.output / "basin_data").exists())

    def test_products_cannot_escape_source_directory(self):
        path = self.release / "daily/products.csv"
        rows = read(path)
        rows[0]["data_path"] = "../delineation/stations.csv"
        write(path, rows)
        with self.assertRaisesRegex(ValueError, "outside"):
            stage_station_data(self.release, self.output)
        self.assertFalse((self.output / "basin_data").exists())


if __name__ == "__main__":
    unittest.main()
