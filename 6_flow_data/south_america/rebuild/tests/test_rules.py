"""Boundary checks for the scientific rules used by a raw-data rebuild."""

from pathlib import Path
import sys, unittest

sys.path[:0] = [
    str(Path(__file__).resolve().parents[1] / "src"),
    str(Path(__file__).resolve().parents[1] / "src/station_pipeline"),
]
import numpy as np
from availability_by_timestep import classify_days, stats, historical
from ina_product_policy import select
from resolve_same_provider_local import protected


class RuleChecks(unittest.TestCase):
    def test_modern_effective_year_boundary(self):
        first = np.datetime64("2000-01-01").astype(int)
        for n, eligible in [(365, False), (366, True)]:
            result = stats(np.arange(first, first + n, dtype="int32"))
            self.assertEqual(
                result["valid_measurement_days_from_1980"] >= 366, eligible
            )

    def test_historical_five_year_boundary(self):
        first = np.datetime64("1960-01-01").astype(int)
        for n, eligible in [(1826, False), (1827, True)]:
            result = historical(np.arange(first, first + n, dtype="int32"))
            self.assertEqual(bool(result.get("historical_window_passes")), eligible)

    def test_daily_cadence_is_separate_from_occasional(self):
        stamps = (
            np.arange(
                np.datetime64("2000-01-01"),
                np.datetime64("2000-01-09"),
                np.timedelta64(1, "D"),
            )
            .astype("datetime64[ns]")
            .astype("int64")
        )
        self.assertEqual(len(classify_days(stamps)["daily"]), 8)
        occasional = np.array(
            ["2000-01-01", "2000-02-01", "2000-03-01"], dtype="datetime64[ns]"
        ).astype("int64")
        self.assertEqual(len(classify_days(occasional)["occasional"]), 3)

    def test_subdaily_month_keeps_single_reading_dates(self):
        days = np.arange(
            np.datetime64("2000-01-01"),
            np.datetime64("2000-01-09"),
            np.timedelta64(1, "D"),
        ).astype("datetime64[ns]")
        stamps = np.concatenate([days, days[:4] + np.timedelta64(1, "h")]).astype(
            "int64"
        )
        self.assertEqual(len(classify_days(stamps)["subdaily"]), 8)
        self.assertEqual(len(classify_days(stamps)["daily"]), 0)

    def test_provider_and_official_id_protection(self):
        rows = {"a": {"source": "HIDROWEB"}, "b": {"source": "HIDROWEB"}}
        context = {
            "a": {"tokens": {("BR_ANA", "1")}},
            "b": {"tokens": {("BR_ANA", "2")}},
        }
        self.assertTrue(protected({"a", "b"}, rows, context))
        rows["b"]["source"] = "ONS"
        self.assertTrue(protected({"a", "b"}, rows, context))
        context["b"]["tokens"] = {("BR_ANA", "1")}
        self.assertFalse(protected({"a", "b"}, rows, context))

    def test_ina_means_and_latest_native_selection(self):
        products = [
            dict(
                definition=dict(product=p, path=str(i)),
                group_valid_days={"daily": 1000, "subdaily": 1000},
            )
            for i, p in enumerate(
                [
                    "var_4_proc_1_series_1:snapshot_2026_11_01",
                    "var_4_proc_1_series_1:snapshot_2026_11_26",
                    "var_40_proc_1_series_2:snapshot_2026_11_26",
                ]
            )
        ]
        self.assertEqual(select(products, "daily"), {2})
        self.assertEqual(select(products, "subdaily"), {1})


class ValueClockChecks(unittest.TestCase):
    def test_daily_reporting_time_and_native_clock(self):
        import tempfile
        from unittest.mock import patch
        from value_samples import verify_export

        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "sample.csv"
            path.write_text("timestamp,discharge_m3_s\n1970-05-27 01:00:00,1.832\n")
            midnight = int(np.datetime64("1970-05-27T00:00:00", "ns").astype("int64"))
            for product, native, passes in [
                ("daily_mean", False, True),
                ("online_instantaneous", True, False),
            ]:
                job = dict(
                    path="original.csv",
                    product=product,
                    date_column="time",
                    value_column="q",
                    native_cadence_classified=native,
                )
                signature = ("daily", "station", product, "time", "q", "original.csv")
                with patch(
                    "value_samples.identifiers", return_value={signature: "test"}
                ), patch(
                    "value_samples.fixtures", return_value={"test": [[midnight, 1.832]]}
                ):
                    if passes:
                        self.assertEqual(
                            verify_export("daily", "station", job, path), 1
                        )
                    else:
                        with self.assertRaises(AssertionError):
                            verify_export("daily", "station", job, path)


if __name__ == "__main__":
    unittest.main()
