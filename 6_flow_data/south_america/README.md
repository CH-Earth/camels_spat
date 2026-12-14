# South America discharge processing

This directory owns the complete discharge curation workflow migrated from the
independent CAMELS-SPAT-SA v4 release dated 7 December 2026. It rebuilds from
original provider observations and bundled source inputs. It does not consume
v4 station tables, observation exports, or earlier measured-date caches.

Run commands from the repository root with Python 3.11 or newer:

```bash
python -m pip install -r 1_Python_setup/1_discharge_requirements.txt
python -B 6_flow_data/run_south_america.py check
python -B -m unittest discover -s python_tests -p 'test_discharge_*.py' -v
python -B 6_flow_data/run_south_america.py rebuild
python -B 6_flow_data/run_south_america.py metadata
python -B 6_flow_data/run_south_america.py stations
```

An existing compatible environment can be used; a full installation of the
legacy forcing/GIS requirements is not required for the discharge commands.
The rebuild driver selects the GDAL/PROJ data files belonging to its Python
environment, avoiding inherited settings from a different Conda environment.

## Data locations

`0_config/discharge_south_america.json` supplies paths relative to the repository:

| Setting | Default |
|---|---|
| Original observations | `../ALL_RAW_DATA_CAMELS_SPAT_SA_Q/` |
| Generated workspace | `../processing_data/temp/discharge_rebuild/` |
| Curated native-data release | `../processing_data/release/discharge/` |
| CAMELS-SPAT metadata | `../processing_data/camels-spat-data/` |
| Station working observations | `../processing_data/camels-spat-data/basin_data/<site_id>/observations/` |

The raw observations and independent `v4` are protected from writes. Rebuild
subprocesses also reject reads from `v4` and `v3`. The bulk provider collection
remains outside Git. Immutable metadata, five indispensable source recoveries, saved human
decisions, and regression fixtures are retained under `rebuild/inputs/` and
`rebuild/tests/` (approximately 20 MB for the migrated package).

## Procedure migration map

| Procedure | Repository-owned implementation |
|---|---|
| Provider readers and numeric/date/quality screening | `rebuild/src/availability_by_timestep.py` |
| Independent timestep assessment and native cadence classification | `rebuild/steps/assess_sources.py`, `rebuild/src/availability_by_timestep.py` |
| Venezuelan source metadata and coordinate recovery | `rebuild/steps/36_recover_venezuela_daily.py` |
| DGA archive partitioning, timestamp conflicts, repeat screening | `rebuild/steps/import_dga_zip.py`, `rebuild/steps/dga_quality.py` |
| INA latest-product policy and Peru identity protections | `rebuild/src/ina_product_policy.py`, `rebuild/src/peru_station_identity.py` |
| Duplicate evidence and pairwise-consistent consolidation | `rebuild/src/station_pipeline/`, `rebuild/steps/12*_*.py` |
| Saved human decisions and explicit source/product choices | `rebuild/steps/25_apply_review_decisions.py`, `rebuild/inputs/manual_review/` |
| Station tables and stable public identifiers | `rebuild/steps/13_publish_timestep_tables.py`, `31_check_station_ids.py` |
| Separate source-product and quality-date export | `rebuild/steps/14_export_separate_timeseries.py` |
| Spatial identity union and crosswalk | `rebuild/steps/build_delineation.py` |
| Native-data release, availability plots, independent validation | `rebuild/steps/publish_release.py`, `release_template/` |
| Master metadata and product bridge | `metadata.py`, `../../4_data_structure_prep/1_prepare_south_america_metadata.py` |
| Station working time-series layout | `station_data.py` (`stations` command) |
| Existing CAMELS-SPAT hourly integration and NetCDF routines | `../../python_cs_functions/time_processing.py` |

`MIGRATION_MANIFEST.csv` records original paths and hashes before the path adapters
were introduced. Scientific curation modules and all 50 immutable inputs remain
byte-identical to their v4 counterparts. The copied historical validation report
is evidence of the original run, not a claim that the migrated code was tested.
New run logs are generated in the configured workspace and release.

## Rebuilding and resuming

The assessed observation cutoffs and scientific selection rules remain frozen
to reproduce v4. All 57,933 source/timestep date sets, the 761 normalized DGA
records, source-value samples, selected identities, and saved decisions must
match the bundled expectations. Deliberate new observations or rule changes
require reviewing the expectations for a subsequent dataset version.

The driver refuses to overwrite an existing completed release. A failed run can
resume from an earlier successful workspace:

```bash
python -B 6_flow_data/run_south_america.py rebuild --start-at assess
```

Use `rebuild --help` to list stages; `--stop-after STEP` limits a run. The final
publication stage creates a `.BUILDING` marker until validation succeeds. An
incomplete release must be inspected before choosing a fresh `--output` path;
the driver does not delete it automatically.

Exported releases carry their own `discharge_build_config.json` with relative
paths and fresh workspace/output defaults. Their `rebuild/rebuild.py` can run
independently of this repository as well as independently of archived v4.

## Master metadata

The metadata command uses the independently rebuilt release, not the archived
v4 folder. It creates `camels_spat_metadata.csv`, `camels_spat_unusable.csv`,
`discharge_products.csv`, and `discharge_metadata_provenance.json`.

There is one row per unique outlet. `site_id` and `Station_id` preserve the full
canonical ID. Country codes use ISO alpha-3; the daily/subdaily catalogue IDs,
providers, source codes, all main products, and explicit product choices remain
separate. Reported area is a reference area; it never substitutes for delineated
`Basin_area_km2`. The initial availability fields are calendar dates, not exact
subdaily timestamps. Missing-hour counts and time zones remain blank until
temporal processing establishes them.

Station observation directories can be created empty with `metadata --create-folders`.
The `stations` command creates and fills them with the curated source products.
Rebuilding metadata over an existing
file requires an explicit `--overwrite`; this avoids erasing later manual or
delineation results accidentally.

## Station working files

The station layout follows the original repository's `observations` naming:

```text
camels-spat-data/
├── camels_spat_metadata.csv
├── discharge_products.csv
└── basin_data/
    └── <site_id>/
        └── observations/
            ├── <site_id>_daily_<product_id>.csv.gz
            ├── <site_id>_daily_<product_id>.valid_dates.npz
            ├── <site_id>_subdaily_<product_id>.csv.gz
            ├── <site_id>_subdaily_<product_id>.valid_dates.npz
            └── discharge_products.csv
```

These are working copies of the independently rebuilt observations, with
byte-for-byte checksum verification. Every product remains separate, including
absorbed alternatives. The local index preserves provider catalogue IDs, roles,
statistics, explicit choices, and source paths. Daily and subdaily products are
placed under their shared canonical outlet using the crosswalk, even when their
provider IDs differ. A station has only the products actually available to it.

The global index gains `working_data_path` and `working_valid_dates_path`, relative
to `metadata_root`. Its original release paths remain available as provenance.
`station_data_provenance.json` records the copy/verification result. Reruns reuse
identical files and refuse to replace changed working files or indexes. Source
data and the validated release are never moved, linked for shared mutation, or
rewritten. Later standardized NetCDF files belong in the same `observations/`
directory. Copying native products does not perform temporal standardization.

## Temporal processing boundary

The reproduced release retains native source clocks and daily statistics. It is
not a standardized hourly NetCDF release. The migrated `provider_summary.csv`
documents evidence and unresolved clock/statistic questions. The metadata bridge
does not assume a time zone, turn daily minima/maxima into means, combine
naturalized and observed flow, or automatically stitch products.

The original hourly routine has regression tests for volume conservation, zero
versus missing flow, boundary windows, duplicate timestamps, and NetCDF round
trips. Its pandas-3 frequency spelling, all-missing sums, unsupported terminal
hour, and nearest-observation boundary handling have been corrected. Applying
these routines to South America requires reviewed provider/product temporal
interpretation and quality mappings. Legacy USA/Canada download notebooks and
the whole-dataset publication script are not South America entry points.
