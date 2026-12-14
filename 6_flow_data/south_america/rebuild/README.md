# Rebuilding CAMELS-SPAT South America v4

> Repository migration: use `../README.md` for the current commands and paths.
> The driver now reads `0_config/discharge_south_america.json` and writes to
> `processing_data/`. The original scientific workflow description follows;
> its historical default paths and validation report describe the source v4.

This folder contains the source readers, filtering and identity rules needed to rebuild the decided v4 release from local observations. It reads the raw provider folder beside v4 and the original metadata and observation recoveries bundled here. No v3 folder, earlier station table, earlier measured-date cache or old plotting folder is required.

## Run

Use Python 3.11 or newer and install the packages in `requirements.txt`. Preflight includes seven rule and reporting-time checks. From the v4 folder:

```bash
python rebuild/rebuild.py --check
python rebuild/rebuild.py --workers 4
```

The default paths are relative to the installed package:

| Purpose | Default location |
|---|---|
| Original provider observations | `../ALL_RAW_DATA_CAMELS_SPAT_SA_Q/` |
| Generated work and diagnostics | `../.v4_rebuild_work/` |
| Rebuilt release for comparison | `../v4_rebuilt/` |

The published v4 is not overwritten. The driver refuses to place its output inside the raw folder, and its subprocess guard prevents writes to raw observations and reads from v3 or the old plots package. The raw-data rebuild can take substantially longer than plotting because it parses the original records again.

Other paths can be supplied explicitly:

```bash
python rebuild/rebuild.py \
  --raw-root /path/to/ALL_RAW_DATA_CAMELS_SPAT_SA_Q \
  --workspace /path/to/generated_work \
  --output /path/to/rebuilt_release \
  --workers 4
```

Use `--start-at STEP` after correcting a failed step, retaining that run's generated workspace. `--stop-after STEP` runs only through a selected stage. A workspace belongs to one set of raw, package and output paths. Start with a new workspace when changing those paths. The final output directory must not already exist. Use the driver's `--help` to list the stage names.

## Processing stages

1. The Venezuelan CSVs are reassessed, their original resource checksums verified, and their coordinates recovered from the supplied contributor catalogues. Conflicting positions remain excluded.
2. The registered provider products are read directly. Numeric values, dates, fill values and quality flags are checked; native timestamps are classified as daily, subdaily or occasional. INA daily means and the latest native products follow the established product policy. Daily and subdaily availability are evaluated independently.
3. The DGA archive is imported and its timestamp-level quality checks are repeated. The original ZIP can be used, or its extracted CSVs under `DGA/streamflow/subdaily/AM006T0027344/`. When using the extracted files, every member is checked against the original uncompressed size and CRC32 before processing. Only the subdaily portion is added to the subdaily assessment.
4. Fresh source counts, eligibility and measured-date sets are checked against the frozen regression expectations. These expectations are used for comparison only and never supply observations or assessed dates.
5. Automatic duplicate detection, remaining-candidate resolution and saved human choices are applied separately to daily and subdaily. Protected provider IDs and keep-separate decisions remain enforced.
6. Station tables, annual availability and discharge products are generated. Stable public product identifiers and the explicitly selected products are retained, while generated cache paths can change between runs.
7. The unique spatial catalogue is derived from the independent daily and subdaily identities, retaining absorbed metadata and the decided outlet-ID reservations. Discharge values are not combined.
8. Original valid discharge samples are compared in every exported product, using calendar dates for declared daily statistics and exact recorded timestamps for native readings. Full normalized DGA observation fields are also checked against the frozen record checksums.
9. Final tables are reduced to the published fields, the standalone plotting inputs are regenerated, and all 64 figures and maps are produced. The rebuilt release is checked for decided station identities, selected sources, product choices, availability, unique outlet IDs and the simulation-period subsets.

Rebuilt discharge CSVs preserve provider fields and source-clock text, so their column layout and compression bytes can differ from the earlier packaged copies. Daily statistical values are checked by their reported calendar day, including daylight-saving reporting times; native values are checked at exact recorded timestamps. Station identities, measured-date sets, source choices and the original discharge samples must match the decided release.

The availability and duplicate thresholds are described in the main v4 README. The observation cutoffs reproduce the assessed source snapshots through 3 December 2026; running the scripts later does not extend those cutoffs.

## Files retained here

`rebuild.py` is the driver. `steps/` contains the processing stages and `src/` contains their shared readers and scientific rules. `runtime/sitecustomize.py` enforces the previous-release and raw-write protections in subprocesses.

`inputs/provider_inventory.csv.gz` contains provider identity, physical metadata and product-reader definitions. Old completeness, eligibility and duplicate outcomes were removed from this configuration. The original inventory metadata are retained separately for official identifiers, source-reported drainage areas and conflict checks. The registry reproduces the locally acquired product snapshot; it is not a live download service or automatic discovery of every newly added provider file.

`inputs/manual_review/` preserves the original human exports and the small comparison context required to interpret them after the Peru identity correction. Generated automatic catalogues are not included. `inputs/product_identifiers.csv.gz` preserves public product IDs, and `inputs/reserved_outlet_ids.json` preserves outlet-ID reservations. Neither contains discharge observations or availability arrays.

The Venezuelan contributor metadata and same-provider coordinate evidence are retained as original source inputs. Five observation recoveries are also bundled: the IDEAM and INAMHI files missing or empty in the provider packaging, and the FIUNA and two MADES publisher downloads acquired later. Their source records are retained because deleting the old release would otherwise lose observations needed to reproduce v4.

`INPUT_MANIFEST.csv` records hashes of these immutable inputs and regression fixtures. `tests/expected_source_availability.csv.gz` stores expected counts and date-set hashes, `tests/expected_dga_records.csv` stores full normalized-record checksums, and `inputs/expected_release.json` stores the decided identities and source choices. `inputs/expected_discharge_samples.json.gz` contains fixed timestamp/value samples for all 14,455 products, used only to check rebuilt exports. A differing rebuild stops for inspection rather than silently changing the published dataset. Deliberately updating observations, inventories or selection rules requires reviewing and updating the regression expectations for the new version.

All generated inventories, date caches, candidate tables and detailed run logs are confined to the separate workspace. They are not added to the published station tables or required as inputs to a fresh rebuild.

## Verification result

The complete workflow was executed from a fresh generated workspace with previous-release reads and raw-file writes blocked. The final result passed all 57,933 exact source/timestep date-set comparisons, all 761 full DGA record comparisons and the original value-sample checks for all 14,455 products. The seven rule tests passed, the decided daily/subdaily identities and all 23 human decisions were preserved, and the regenerated release passed its full validation after producing all 64 figures/maps. The tested Python and package versions are recorded in validation_report.json.
