"""Scientific invariants for the existing discharge transformations."""
from pathlib import Path
import importlib.util
import io
import tempfile
import unittest

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("discharge_core", ROOT / "python_cs_functions/time_processing.py")
core = importlib.util.module_from_spec(spec)
spec.loader.exec_module(core)
download_spec = importlib.util.spec_from_file_location("discharge_download", ROOT / "python_cs_functions/download.py")
download = importlib.util.module_from_spec(download_spec)
download_spec.loader.exec_module(download)


def hourly(values, times=None, centered=False):
    if times is None:
        times = pd.date_range("2000-01-01", periods=len(values), freq="15min")
    frame = pd.DataFrame({"q": values}, index=times)
    return core.resample_arbitrary_flux_observations_to_hourly(frame, data="q", center_window=centered)[1]


class DischargeChecks(unittest.TestCase):
    def test_constant_flow_and_input_unchanged(self):
        frame = pd.DataFrame({"q": [10.] * 13}, index=pd.date_range("2000-01-01", periods=13, freq="15min"))
        original = frame.copy()
        _, result = core.resample_arbitrary_flux_observations_to_hourly(frame, data="q", center_window=False)
        np.testing.assert_allclose(result.q, [10., 10., 10.])
        pd.testing.assert_frame_equal(frame, original)

    def test_linear_flow_conserves_volume(self):
        result = hourly(np.arange(13) * 2.5)
        np.testing.assert_allclose(result.q, [5., 15., 25.])
        self.assertAlmostEqual(float(result.q.sum() * 3600), 0.5 * 30 * 3 * 3600)

    def test_irregular_observations(self):
        times = pd.to_datetime(["2000-01-01 00:00", "2000-01-01 00:10", "2000-01-01 00:40", "2000-01-01 01:00"])
        result = hourly([0., 12., 6., 18.], times)
        # Three trapezoids: 3600 + 16200 + 14400 cubic metres.
        np.testing.assert_allclose(result.q, [34200 / 3600])

    def test_all_missing_stays_missing(self):
        result = hourly([np.nan] * 13)
        self.assertTrue(result.q.isna().all())
        self.assertTrue(result.based_on_obs.eq(0).all())

    def test_genuine_zero_flow_stays_zero(self):
        result = hourly([0.] * 13)
        np.testing.assert_array_equal(result.q, [0., 0., 0.])

    def test_long_gap_remains_missing(self):
        times = pd.to_datetime(["2000-01-01 00:00", "2000-01-01 00:30", "2000-01-01 04:00", "2000-01-01 04:30"])
        result = hourly([10., 10., 10., 10.], times)
        self.assertTrue(pd.isna(result.loc["2000-01-01 02:00", "q"]))

    def test_no_unsupported_final_hour(self):
        result = hourly([10.] * 13)
        self.assertEqual(result.index[-1] + pd.Timedelta(hours=1), pd.Timestamp("2000-01-01 03:00"))

    def test_partial_boundary_hours_are_not_reported_as_full_means(self):
        times = pd.date_range("2000-01-01 00:15", "2000-01-01 03:15", freq="15min")
        result = hourly([10.] * len(times), times)
        self.assertEqual(list(result.index), list(pd.date_range("2000-01-01 01:00", periods=2, freq="h")))

    def test_centered_window_bounds(self):
        result = hourly([10.] * 13, centered=True)
        self.assertEqual(list(result.index), list(pd.date_range("2000-01-01 01:00", periods=2, freq="h")))
        np.testing.assert_allclose(result.q, [10., 10.])

    def test_unsorted_input(self):
        times = pd.date_range("2000-01-01", periods=13, freq="15min")[::-1]
        np.testing.assert_allclose(hourly([10.] * 13, times).q, [10., 10., 10.])

    def test_conflicting_timestamps_require_provider_resolution(self):
        times = pd.to_datetime(["2000-01-01 00:00", "2000-01-01 00:00", "2000-01-01 01:00"])
        with self.assertRaisesRegex(ValueError, "repeated timestamps"):
            hourly([1., 2., 3.], times)

    def test_boundary_extension_uses_nearest_future_observation(self):
        times = pd.to_datetime(["2000-01-01 01:00", "2000-01-01 01:15", "2000-01-01 01:45"])
        frame = pd.DataFrame({"q": [np.nan, 2., 10.], "is_obs": [0, 1, 1]}, index=times)
        result = core.fill_data_gaps_on_integration_bounds(frame, data="q", center_window=False)
        self.assertEqual(result.q.iloc[0], 2.)

    def test_usgs_unit_conversion(self):
        source = io.StringIO("time,obs_00060,based_on_obs,minimum_data_quality\n2000-01-01 00:00,1,1,A\n")
        np.testing.assert_allclose(core.prep_subdaily_country_csv_for_netcdf(source, "USA").q_obs, [0.0283168466])

    def test_half_hour_timezone_offset(self):
        offset = core.relative_utc_to_timedelta(core.tz_abbreviation_to_utc("NST"))
        self.assertEqual(pd.Timedelta(offset), pd.Timedelta(hours=-3.5))

    def test_lowest_quality_flag(self):
        self.assertEqual(core.select_minimal_usgs_data_quality_flag(["A:[91]", "P", "A"]), "P")

    def test_canonical_south_america_observation_path(self):
        frame = pd.DataFrame([dict(Country="CHL", Station_id="CL_001", site_id="CL_001")])
        with tempfile.TemporaryDirectory() as directory:
            paths = download.prepare_flow_download_outputs(frame, 0, directory)
            self.assertEqual(paths[1], "CL_001")
            self.assertEqual(paths[-1], Path(directory) / "basin_data/CL_001/observations/CL_001_hourly_flow_observations.nc")

    def test_legacy_observation_path(self):
        frame = pd.DataFrame([dict(Country="USA", Station_id="001")])
        with tempfile.TemporaryDirectory() as directory:
            paths = download.prepare_flow_download_outputs(frame, 0, directory)
            self.assertEqual(paths[-1], Path(directory) / "basin_data/USA_001/observations/USA_001_hourly_flow_observations.nc")

    def test_hourly_netcdf_round_trip(self):
        import xarray as xr
        frame = pd.DataFrame({"q_obs": [0., np.nan, 2.], "q_obs_data_quality": ["A", "nan", "P"], "q_obs_is_ice_affected": [0, 0, 1]}, index=pd.date_range("2000-01-01", periods=3, freq="h", name="time"))
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "hourly.nc"
            ds = core.subdaily_flow_csv_to_netcdf(frame, path, "USA", "001", "EST", False)
            ds.close()
            with xr.open_dataset(path) as result:
                np.testing.assert_allclose(result.q_obs, frame.q_obs, equal_nan=True)
                self.assertEqual(result.q_obs.attrs["units"], "m3 s-1")
                self.assertEqual(result.time_bnds.attrs["time_zone"], "EST")
                np.testing.assert_array_equal(result.time_bnds.isel(nbnds=1) - result.time_bnds.isel(nbnds=0), np.repeat(np.timedelta64(1, "h"), 3))
                self.assertEqual(result.attrs["station"], "001")

    def test_daily_netcdf_preserves_leap_day_and_missing_values(self):
        import xarray as xr
        frame = pd.DataFrame({"q_obs": [1., np.nan, 0.], "q_obs_data_quality": ["A", "nan", "A"], "q_obs_tz_cd": ["EST"] * 3}, index=pd.date_range("2000-02-28", periods=3, freq="D", name="time"))
        frame["time_bnds_l"] = frame.index
        frame["time_bnds_r"] = frame.index + pd.Timedelta(days=1)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "daily.nc"
            ds = core.daily_flow_csv_to_netcdf(frame, path, "USA", "001")
            ds.close()
            with xr.open_dataset(path) as result:
                np.testing.assert_allclose(result.q_obs, [1., np.nan, 0.], equal_nan=True)
                self.assertEqual(str(result.time.values[1])[:10], "2000-02-29")
                np.testing.assert_array_equal(result.time_bnds.isel(nbnds=1) - result.time_bnds.isel(nbnds=0), np.repeat(np.timedelta64(1, "D"), 3))


if __name__ == "__main__":
    unittest.main()
