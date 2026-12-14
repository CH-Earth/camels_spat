"""Check source identity and availability semantics across the metadata bridge."""
from pathlib import Path
import csv
import importlib.util
import json
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("sa_metadata", ROOT / "6_flow_data/south_america/metadata.py")
metadata = importlib.util.module_from_spec(spec)
spec.loader.exec_module(metadata)


def write(path, rows, fields=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields or list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def fixture(root):
    write(root / "delineation/stations.csv", [dict(site_id="CL_001", latitude=-35, longitude=-71, name="River", country="Chile", main_source="CR2", drainage_area_km2=123)])
    write(root / "delineation/station_crosswalk.csv", [dict(timestep=g, site_id=s, delineation_site_id="CL_001") for g, s in [("daily", "CL_001"), ("subdaily", "CL_DGA_001")]])
    for group, sid, source in [("daily", "CL_001", "CR2"), ("subdaily", "CL_DGA_001", "DGA")]:
        write(root / group / "stations.csv", [dict(site_id=sid, source_station_id="001", main_source=source, valid_measured_days=366, start_date="2000-01-01", end_date="2001-01-01", coordinate_check_needed="False")])
        write(root / group / "products.csv", [dict(product_id=f"{group}_p{i}", site_id=sid, source=source, source_role="main", selected_by_user=str(i == 1), aggregation="unspecified", flow_type="river_discharge") for i in [0, 1]])


class MetadataChecks(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.release = self.root / "release"
        fixture(self.release)

    def test_independent_sources_and_explicit_choices(self):
        rows, unavailable, products = metadata.build_tables(self.release)
        self.assertEqual(len(rows), 1)
        row = rows[0]
        self.assertEqual((row["site_id"], row["Station_id"]), ("CL_001", "CL_001"))
        self.assertEqual(row["Country"], "CHL")
        self.assertEqual(row["daily_source"], "CR2")
        self.assertEqual(row["subdaily_source"], "DGA")
        self.assertEqual(row["subdaily_site_id"], "CL_DGA_001")
        self.assertEqual(row["daily_selected_product_id"], "daily_p1")
        self.assertEqual(len(json.loads(row["daily_main_product_ids"])), 2)
        self.assertEqual(len(products), 4)
        self.assertFalse(unavailable)

    def test_no_invented_hourly_coverage_timezone_or_delineated_area(self):
        rows, _, _ = metadata.build_tables(self.release)
        row = rows[0]
        self.assertEqual(row["flow_obs_missing_hourly"], "")
        self.assertEqual(row["flow_obs_missing_daily"], "")
        self.assertEqual(row["iv_flow_obs_timezone"], "")
        self.assertEqual(row["Basin_area_km2"], -999)
        self.assertEqual(row["Ref_area_1_km2"], "123")

    def test_missing_timestep_does_not_remove_outlet(self):
        write(self.release / "subdaily/stations.csv", [], ["site_id"])
        write(self.release / "subdaily/products.csv", [], ["product_id"])
        write(self.release / "delineation/station_crosswalk.csv", [dict(timestep="daily", site_id="CL_001", delineation_site_id="CL_001")])
        rows, unavailable, _ = metadata.build_tables(self.release)
        self.assertEqual(len(rows), 1)
        self.assertFalse(rows[0]["has_subdaily"])
        self.assertEqual(unavailable[0]["Missing"], "iv")

    def test_reject_ambiguous_crosswalk(self):
        path = self.release / "delineation/station_crosswalk.csv"
        rows = metadata.read(path)
        write(path, rows + rows[:1])
        with self.assertRaisesRegex(ValueError, "Ambiguous"):
            metadata.build_tables(self.release)

    def test_write_provenance_without_creating_station_folders(self):
        output = self.root / "metadata"
        result = metadata.create_metadata(self.release, output)
        self.assertEqual(result["outlets"], 1)
        self.assertEqual(len(result["inputs_sha256"]), 6)
        self.assertFalse((output / "basin_data").exists())
        with self.assertRaises(FileExistsError):
            metadata.create_metadata(self.release, output)

    def test_station_folders_use_canonical_id(self):
        output = self.root / "metadata"
        metadata.create_metadata(self.release, output, create_folders=True)
        self.assertTrue((output / "basin_data/CL_001/observations").is_dir())
        self.assertFalse((output / "basin_data/CHL_CL_001").exists())


if __name__ == "__main__":
    unittest.main()
