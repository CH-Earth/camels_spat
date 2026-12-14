# CAMELS-SPAT South America v4 standalone plots

This folder contains an editable notebook, a batch script and five local data inputs. It produces the final v4 availability figures and simulation-window tests: 7,166 daily stations, 4,074 subdaily stations and a spatial catalogue of 8,574 unique outlets. The files can be moved independently of the main release. No raw observations, other project versions or internet connection are required after installing the listed Python packages.

## Use

Open `plot_data_availability.ipynb` and run setup before the individual figure cells, or use Run All. Each histogram, CDF, map and selection curve has its own code cell. All plotting functions are included in the notebook. Edit the settings for colours, marker sizes, histogram bins, figure dimensions and output paths. Saved notebook outputs are cleared to avoid embedding duplicate images.

For the same suite in batch mode, run `python plot_data_availability.py`. The batch script has its own editable plotting functions. Both workflows save individual white-background PNGs with black labels; histograms/CDFs show median lines and plots have gridlines. No PDFs or extra JSON reports are generated.

## Five inputs

1. `inputs/daily/stations.csv`: daily coordinates and availability summaries.
2. `inputs/subdaily/stations.csv`: equivalent subdaily summaries.
3. `inputs/annual_valid_measured_days.csv.gz`: main-provider measured dates per station, timestep and calendar year.
4. `inputs/map_boundaries/ne_110m_admin_0_countries.geojson`: country polygons.
5. `inputs/delineation/data_availability.csv`: selected-outlet-source availability for the three fixed simulation windows.

`input_provenance.json` is the only JSON support file. Both workflows read it to verify the five input hashes. Annual totals are also reconciled with station summaries. It should remain beside the notebook.

## Outputs

- `figures/daily/` and `figures/subdaily/`: 16 figures per dataset, including histograms, CDFs, coverage heatmaps/stacked bars and 20-/30-year rolling-window counts.
- `maps/daily/` and `maps/subdaily/`: 12 maps per dataset, including first/last measured year, total effective years, decade/window coverage and >20-year selections.
- `figures/selection_tests/`: three curves and their CSV tables, showing the retained count for minimum effective-year requirements in 1980–2019, 1990–2019 and 2000–2019.
- `maps/delineation/`: three outlet window maps plus the decided ≥20-year selection for 1980–2019 and >20-year selection for 1990–2019.

Daily coverage distributions use decades and effective-year bands. Subdaily distributions use calendar years from 2000 onward and percentage-of-year bands. The colour bars on maps show effective years. All 64 images are separate figures, with no subplot panels.

## Definitions

Effective years = distinct valid measured dates / 365.25. A subdaily date with observations counts once and does not imply complete within-day sampling. Annual tables use each daily/subdaily station's main provider only. Outlet window statistics use its selected main provider and count overlapping daily/subdaily dates once; no discharge series are combined.

For minimum-data curves, the ≥ threshold is converted to whole measured dates by rounding upward. Existing >20-year maps use the strict threshold of 7,306 dates; the ≥20-year outlet selection uses 7,305 dates. The complete station catalogues are not changed by these tests.

The data assessment is frozen at 3 December 2026. `ASSESSMENT_END_EXCLUSIVE` is 4 December 2026, including the last assessment day when shading incomplete periods. The release was packaged on 7 December 2026; this does not extend observation records. Changing a plot setting does not download data.
