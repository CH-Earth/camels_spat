"""Verify that scientific procedures and immutable inputs survived migration."""
from pathlib import Path
import csv
import hashlib
import importlib.util
import json
import shutil
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "6_flow_data/south_america"
spec = importlib.util.spec_from_file_location("sa_config_test", BASE / "rebuild/src/config.py")
config = importlib.util.module_from_spec(spec)
spec.loader.exec_module(config)


class MigrationChecks(unittest.TestCase):
    def test_scientific_code_preserved(self):
        adapted = {"rebuild/rebuild.py", "rebuild/src/config.py", "rebuild/steps/publish_release.py"}
        checked = 0
        with (BASE / "MIGRATION_MANIFEST.csv").open() as handle:
            for row in csv.DictReader(handle):
                target = row["destination"]
                if target.endswith(".py") and target not in adapted:
                    self.assertEqual(hashlib.sha256((BASE / target).read_bytes()).hexdigest(), row["sha256"], target)
                    checked += 1
        self.assertGreaterEqual(checked, 35)

    def test_all_immutable_input_hashes(self):
        with (BASE / "rebuild/INPUT_MANIFEST.csv").open() as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual(len(rows), 50)
        for row in rows:
            self.assertEqual(hashlib.sha256((BASE / "rebuild" / row["path"]).read_bytes()).hexdigest(), row["sha256"], row["path"])

    def test_generated_paths_do_not_overlap_inputs_or_each_other(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            raw, work, output = base / "raw", base / "work", base / "release"
            config.validate_destinations(raw, work, output)
            for w, o in [(raw / "work", output), (work, raw), (work, work / "release"), (config.REPOSITORY_ROOT / "work", output)]:
                with self.assertRaises(ValueError):
                    config.validate_destinations(raw, w, o)

    def test_exported_release_resolves_its_own_configuration(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            release = base / "published"
            path = release / "rebuild/src/config.py"
            path.parent.mkdir(parents=True)
            shutil.copy2(BASE / "rebuild/src/config.py", path)
            settings = dict(raw_root="../raw", workspace="../work", release="../next_release", metadata_root="../metadata", project_root="..", workers=2)
            (release / "discharge_build_config.json").write_text(json.dumps(settings))
            spec = importlib.util.spec_from_file_location("exported_configuration_test", path)
            exported = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(exported)
            self.assertEqual(exported.RAW_ROOT, (base / "raw").resolve())
            self.assertEqual(exported.PROJECT_ROOT, base.resolve())
            self.assertEqual(exported.TEMPLATE, release.resolve())


if __name__ == "__main__":
    unittest.main()
