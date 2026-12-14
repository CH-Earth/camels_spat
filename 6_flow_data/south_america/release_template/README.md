# CAMELS-SPAT South America, v4

Release date: 7 December 2026. V4 contains the decided daily and subdaily station datasets and a spatial catalogue for catchment delineation. It packages the validated v3 results, including the 130 Venezuelan daily stations and 570 Chilean DGA subdaily stations. No new eligibility or duplicate decisions were introduced during packaging, and the original discharge values and quality information were preserved.

| Catalogue | Stations | Discharge products |
|---|---:|---:|
| Daily | 7,166 | 10,150 |
| Subdaily | 4,074 | 4,305 |
| Unique delineation outlets | 8,574 | Spatial metadata only |

The source observations were assessed through 3 December 2026, with each collection retaining its documented snapshot cutoff. The publication date does not extend the observations. CAMELS and GRDC are excluded. Daily and subdaily eligibility and source choices remain independent.

## Files to use

- [CAMELS-SPAT-SA-v4-filtering-and-duplicate-rules.docx](CAMELS-SPAT-SA-v4-filtering-and-duplicate-rules.docx): Word document with separate daily and subdaily filtering, duplicate and main-source selection rules.
- `daily/stations.csv`: final daily stations, source identity, physical metadata and data availability.
- `subdaily/stations.csv`: equivalent final subdaily catalogue.
- `daily/stations_basic.csv` and `subdaily/stations_basic.csv`: simplified station lists with exactly `site_id, latitude, longitude, name, country, source, delineation_status`. `source` retains that timestep catalogue's selected provider.
- `daily/products.csv` and `subdaily/products.csv`: product indexes linking stations to their actual discharge files and valid-date masks.
- `daily/timeseries/` and `subdaily/timeseries/`: original published CSV products and their final quality-date companions, organised by provider. Filenames start with an ASCII-safe form of the public station ID; catalogue IDs retain their original spelling.
- `delineation/stations.csv`: the complete unique outlet list, with `site_id, latitude, longitude, name, country, main_source, drainage_area_km2`.
- `delineation/stations_basic.csv`: all 8,574 unique outlets in a QGIS-ready seven-column table, including `source` and historical `delineation_status`; its CSVT companion preserves column types.
- `delineation/station_metadata.csv`: daily/subdaily links and compact metadata from all contributing records, including alternative coordinates and areas.
- `delineation/station_crosswalk.csv`: links each daily/subdaily station ID to its unique delineation ID.
- [delineation/previous_run_status/README.md](delineation/previous_run_status/README.md): historical v1 delineation statuses matched to the current outlets, with failed/unfinished follow-up lists and unresolved associations.
- `delineation/data_availability.csv`: effective years for the selected outlet source in 1980–2019, 1990–2019 and 2000–2019.
- `plots_v4_standalone/`: the editable notebook, batch plotting script, five local inputs and final figures/maps.
- [dams/README.md](dams/README.md): supplied GDW v1.0 dam inventory, South American attribute tables and map. This ancillary assessment does not change station selection.
- `rebuild/`: raw-data rebuild code, immutable source metadata, saved choices and regression checks. See `rebuild/README.md`.
- `data_dictionary.csv`: definitions and units of every published table column.
- `station_counts.csv`: country counts for both datasets and their unique spatial union.
- `MANIFEST.csv`, `validate_release.py` and `validation_report.json`: file integrity inventory and independent release checks.

The CSVT files beside catalogues preserve identifiers as text and coordinates/areas as numbers when importing into QGIS. Select longitude as X and latitude as Y. Primary coordinate datums and outstanding outlet checks are retained rather than replaced by assumed coordinates.

## Identifiers and selected sources

`site_id` is the public country-and-source-code identifier inherited from the decided dataset. Internal candidate hashes have been removed from the station catalogues. IDs are unique within daily, within subdaily, and within the delineation catalogue. The same physical station can occur in both timestep datasets; use the crosswalk when comparing them.

`main_source` is the selected source of the station metadata and availability statistics. Original provider codes and aliases remain separate, which is important for ANA Peru catalogue IDs and reported station codes. The Venezuelan source remains `HYDROSHARE_Venezuela`, while its original INAMEH producer attribution and coordinate provenance are retained.

Product index `source_role=main` identifies products from the chosen provider. `source_role=absorbed` identifies preserved alternative-source products; these do not become additional station rows or change main-source availability. `selected_by_user=True` marks an explicitly chosen product. All eight explicit product choices and all 23 human duplicate decisions are preserved. Multiple genuine products from one provider remain separate, and no provider observations were stitched or averaged during packaging.

Suppressed station metadata are retained in the `absorbed_*` columns, with their IDs, names, original coordinates, areas and periods. The compact JSON fields contain final source metadata only. Old candidate, review, selection-step, workflow-version and recovery-history columns are excluded.

## Daily and subdaily observations

Daily describes the assigned sampling/product timestep, not a guarantee that every value is a daily mean. Product index `aggregation` distinguishes `daily_mean`, `daily_minimum`, `daily_maximum`, `instantaneous` and `unspecified`. Where the provider's averaging method was not established, it remains unspecified. The `flow_type` field distinguishes ordinary river discharge from naturalized discharge. ONS products are restricted to naturalized Q (`val_vazaonatural`) and ordinary fluviometric daily Q (`val_vazaomedia`); dam operational/component products are absent. River discharge affected by reservoirs remains eligible.

Declared daily and subdaily products retain their documented cadence. For native/irregular records, a month was classified as subdaily when it contained at least seven measured dates, at least three dates with multiple distinct timestamps, and multiple observations on at least half of measured dates. Single-reading dates in such a month remain subdaily. Otherwise, individual multi-timestamp dates remain subdaily; remaining single-reading dates qualify as daily when the month has at least seven measured dates and at least half of adjacent measured-date gaps equal one day. Other readings remain occasional and are excluded from these two datasets.

The discharge CSVs preserve source clocks, values, quality labels and original provenance fields. Each `.valid_dates.npz` is a final quality companion, containing an integer `valid_dates` array in days since 1970-01-01. It records dates admitted to that product's timestep and availability assessment. It is not a working cache. The product index also preserves `nonnegative_only` and `missing_values_json` from the assessed product quality definition. Quality flags inside a CSV still apply to individual observations; a qualifying date does not make every reading on that date valid. A simple reader is:

```python
from pathlib import Path
import numpy as np
import pandas as pd

folder = Path("daily")
products = pd.read_csv(folder / "products.csv", dtype=str, keep_default_na=False)
chosen = products.loc[products.source_role.eq("main")].iloc[0]
q = pd.read_csv(folder / chosen.data_path)
with np.load(folder / chosen.valid_dates_path, allow_pickle=False) as z:
    valid_dates = z["valid_dates"].astype("datetime64[D]")
```

## Availability and duplicate rules

Stations require valid primary coordinates and actual eligible numeric discharge. Within each provider and timestep, a measured calendar date is counted once across that source's products. Availability does not pool providers or daily/subdaily observations. Effective years are distinct valid measured dates divided by 365.25. A subdaily measured date does not imply complete hourly coverage.

Records containing valid observations from 1 January 1980 onward require at least 366 valid measured dates in that period. A shorter modern record cannot qualify through its older history. Records entirely before 1980 require at least 1,827 measured dates within one consecutive ten-calendar-year window ending by 31 December 1979. Inventory operational status and observations in 2026 do not override these requirements.

Duplicate confirmation applies only between providers. Different IDs within one provider or an explicitly shared official coding system remain separate, including through indirect chains. Matching official IDs require independent coordinates within 20 km and no blocking metadata conflict. ONS F-numeric identifiers are compared by their numeric part with ANA HidroWeb codes. Exact normalized-name matches require coordinates within 10 km, independent corroboration and adequately supported KGE ≥0.97. Exactly equal coordinates require name similarity ≥90%, independent corroboration and KGE ≥0.97. Adequately supported KGE ≥0.99 can confirm a nominated pair without overriding provider/identifier or whole-group protections. All members of a group must be compatible. Reported drainage-area disagreement greater than 25% blocks metadata-based confirmation; comparable areas within 10% can corroborate a match. A shared official-ID anchor can resolve river-label-only or absent-corroboration cases when every member is within 20 km and no other hard conflicts occur. Without that anchor, the river-label exception requires exact normalized names, separation within 10 km and adequate KGE ≥0.99.

KGE support requires at least 365 overlapping dates, at least 100 overlapping dates with Q greater than 0.01 m³/s in either series, and at least 20 distinct values in each series. The lower KGE across reference directions is used. Naturalized and ordinary observed products are not compared. Unresolved pairs were addressed by the preserved human choices. There are no pending duplicate pairs in this release.

Automatic main-source selection uses more valid measured dates, then the latest valid observation and a stable provider identifier. CR2 is preferred to DGA when counts and periods are identical. Explicit source/product choices take precedence. The resulting identities and selected sources were frozen for v4; packaging did not rerun curation.

## Delineation and simulation-period selections

The full delineation catalogue contains 8,574 unique outlet points, not catchment polygons. It reuses the decided daily/subdaily spatial identities and preserves the chosen main coordinates and reported drainage areas. A missing reported area remains blank; modelled areas were not substituted. Source-coordinate uncertainty and alternative positions remain in the metadata for later outlet checking.

Two decided subsets are included and are deliberately named by their different conditions:

- `delineation/stations_1980_2019_at_least_20.csv`: **2,996 outlets** with at least 20 effective years in 1980–2019 (≥7,305 dates).
- `delineation/stations_1990_2019_more_than_20.csv`: **2,692 outlets** with more than 20 effective years in 1990–2019 (≥7,306 dates).

For these spatial selections only, valid dates are pooled across daily and subdaily products from the outlet's chosen main provider, with overlapping dates counted once. Discharge values remain separate. Both subsets were checked against the previously decided outlet files. They do not replace or further filter the full daily/subdaily catalogues.

## Figures and editable notebook

Open `plots_v4_standalone/plot_data_availability.ipynb` or run `python plots_v4_standalone/plot_data_availability.py`. The plotting folder can be moved by itself after installing its listed packages. It does not read v3, raw provider data or the discharge folders.

The package contains 64 individual PNGs: 32 daily/subdaily distribution and rolling-window figures, three minimum-data requirement curves, 24 daily/subdaily maps and five outlet maps. The existing 20- and 30-year rolling-window plots count stations with at least ten effective years. The new curves test minimum effective-year requirements in 1980–2019, 1990–2019 and 2000–2019 for daily stations, subdaily stations and unique outlets. These are sensitivity analyses, not additional catalogue filters. Maps use `plasma_r`; stations below a displayed selection threshold are grey. No PDFs are produced.

## Rebuild from raw observations

Run `python rebuild/rebuild.py --check` to check the code, scientific packages and bundled input hashes, then `python rebuild/rebuild.py --workers 4` to rebuild the release. The default raw folder is `../ALL_RAW_DATA_CAMELS_SPAT_SA_Q/`; generated work goes to `../.v4_rebuild_work/` and the rebuilt release goes to `../v4_rebuilt/`. The published v4 is not overwritten. Paths can be supplied with `--raw-root`, `--workspace` and `--output`.

The rebuild reads original observations again, repeats the DGA and Venezuela processing, independently assesses daily/subdaily availability, recalculates duplicates, replays the saved decisions, generates the unique delineation catalogue and regenerates the plots. It does not read v3 or old plotting folders. Original metadata, five indispensable observation recoveries and the saved human choices are bundled under `rebuild/inputs/`. Source-reader configuration and regression expectations reproduce the decided observation snapshot; see [the rebuild guide](rebuild/README.md) for stages, resuming and deliberate updates.

## Verification

Run `python validate_release.py` from this folder, or provide its full path from another working directory. The checks do not require v3 or the original provider folders. Every published discharge product and valid-date mask is checked by SHA-256. Main-source availability and completeness are recomputed from the date arrays, all decided identities and explicit choices are verified, and outlet links and simulation-period selections are checked independently. Provider/statistic samples check that admitted dates occur in actual numeric discharge observations. Plotting inputs are reconciled with the recomputed counts.

Editing the notebook or regenerating plots changes the hashes of those files. Keep an untouched release copy for comparison when creating edited derivatives.

The published folders contain final tables, observations, quality companions, documentation and plots. The `rebuild/` folder contains the source code and immutable inputs needed to reproduce them. Generated inventories, candidate tables and date caches are written to a separate workspace, keeping them out of the release catalogues. Raw provider collections remain unchanged.

The raw-data rebuild was tested on 7 December 2026 with access to v3 and the old plotting folders blocked. All 57,933 source/timestep measured-date sets matched, all 761 normalized DGA station records matched in every observation field, and 462,219 original value samples were verified across 14,455 products. The rebuilt release reproduced the decided station identities, source/product choices, unique outlets and all 64 figures/maps. See [the raw rebuild verification report](rebuild/validation_report.json). The original raw provider folder is the only external data folder needed for rebuilding; it is not needed to use the published datasets or standalone plots.

## Stations by country

| Country or territory | Daily | Subdaily | Unique outlets |
|---|---:|---:|---:|
| Argentina | 345 | 21 | 345 |
| Brazil | 4,083 | 2,799 | 5,464 |
| Chile | 774 | 570 | 799 |
| Colombia | 1,018 | 560 | 1,020 |
| Ecuador | 169 | 0 | 169 |
| French Guiana | 53 | 45 | 53 |
| Paraguay | 3 | 0 | 3 |
| Peru | 518 | 12 | 518 |
| Uruguay | 73 | 67 | 73 |
| Venezuela | 130 | 0 | 130 |
| **Total** | **7,166** | **4,074** | **8,574** |

## Dam inventory

The ancillary `dams/` folder contains the user-supplied GDW v1.0 geodatabase and its technical PDF, plus tables for 6,235 South American dam/barrier locations and a static PNG map. Run `python dams/build_dam_inventory.py` to regenerate these outputs. The map uses GDW river-associated point coordinates. Missing values and estimated capacities are documented in the field dictionary. GDW per-dam DOR is not a cumulative upstream station-regulation assessment. The daily/subdaily station and discharge files are unchanged.

## Historical delineation status crosswalk

The supplementary assessment prepared on 9 December 2026 links 8,199 current outlets to the old 8,710-entry station catalogue. The supplied v1 run-status file contains only 1,431 records; 1,256 unique current outlets have at least one confidently linked run result. The full history, 175 outlets with failed-validation records, 155 with unfinished records, and uncertain/unmatched associations are saved in `delineation/previous_run_status/`. Statuses may overlap when old source records now correspond to one outlet. Three failed cases also have a READY input at the current coordinates (within 1 m); the focused failure follow-up file contains the other 172. These are historical results, not validation of current basin geometry. Detailed failure logs and actual basin files were not supplied. No final station metadata or discharge observations were changed.

## Simplified station lists with historical delineation status

`daily/stations_basic.csv` contains all 7,166 daily stations, `subdaily/stations_basic.csv` contains all 4,074 subdaily stations, and `delineation/stations_basic.csv` contains all 8,574 unique delineation outlets, with no additional filtering. The delineation export is a spatial catalogue only; discharge observations remain separated into daily and subdaily. Each preserves its own catalogue's IDs, coordinates, country and selected provider (`source`, renamed from `main_source`). Embedded commas in simplified station display names are replaced with spaces to prevent shifted columns when CSV quoting is ignored during import. Original station names remain in the complete `stations.csv` files. The seven-column files have CSVT companions for QGIS.

`delineation_status` is joined through `delineation/station_crosswalk.csv` for daily/subdaily, or directly by the unique outlet ID for the delineation export, to the historical v1 status assessment. It does not independently validate the exact coordinates of each daily/subdaily product. Values are `READY`, `FAILED_VALIDATION`, `NOT_FINISHED`, `MIXED_RESULTS`, `NO_STATUS_RECORD`, `UNCONFIRMED_MATCH` or `NO_CATALOGUE_MATCH`. `MIXED_RESULTS` preserves different historical outcomes for the same consolidated outlet. The last three labels describe missing or uncertain historical information, not results returned by the delineation script. Detailed historical positions and individual outcomes remain in `delineation/previous_run_status/`.

Run `python delineation/previous_run_status/export_basic_stations.py` to regenerate the simplified files after updating the full station tables or historical status assessment. Add `--check` to verify the existing exports without writing. The complete `stations.csv` files and discharge products remain unchanged.
