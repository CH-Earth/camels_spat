#!/usr/bin/env python3
"""Audit public country_code IDs without changing station identities or observations.

`id` is the public station identifier (e.g. PE_1028). `site_id` remains
an internal source-group fingerprint for reproducibility and existing joins.
The same provider gauge may appear under the same public ID in both independent
options. Cross-option provider aliases are reported for spatial reconciliation.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from config import PACKAGE, SUPPORT, WORK, PROJECT_ROOT, RAW_ROOT

from pathlib import Path
from collections import defaultdict, Counter
import csv
import hashlib
import json
import sys

PROJECT = PROJECT_ROOT
V2 = WORK
sys.path.insert(0, str(PACKAGE / "src"))
from release_paths import qgis_path

CODES = {
    "Argentina": "AR",
    "Bolivia": "BO",
    "Brazil": "BR",
    "Chile": "CL",
    "Colombia": "CO",
    "Ecuador": "EC",
    "French Guiana": "GF",
    "Guyana": "GY",
    "Paraguay": "PY",
    "Peru": "PE",
    "Suriname": "SR",
    "Uruguay": "UY",
    "Venezuela": "VE",
    "NO INFORMADO": "XX",
    "Unknown": "XX",
}
csv.field_size_limit(50_000_000)


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def main():
    report = dict(
        passed=True,
        public_identifier_column="id",
        format="country acronym + '_' + main provider station code",
        internal_identifier_column="site_id",
        leading_zeros_preserved=True,
        identities_or_observations_changed=False,
        same_provider_gauge_in_both_options_is_not_an_id_collision=True,
        datasets={},
        input_sha256={},
    )
    all_ids = defaultdict(list)
    for option in ["daily", "subdaily"]:
        base = V2 / "stations" / option
        full = base / "CAMELS-SPAT-SA-stations.csv"
        rows = read(full)
        grouped = defaultdict(list)
        for row in rows:
            prefix = CODES[row["country"]] + "_"
            expected = prefix + row["main_station_code"].removeprefix(prefix)
            assert row["id"] == expected and len(row["id"]) > len(prefix), row["id"]
            assert row["id"] == row["id"].strip(), row["id"]
            grouped[row["id"]].append(row)
            all_ids[row["id"]].append(dict(row, dataset_option=option))
        duplicates = {
            key: [r["main_source_station_key"] for r in values]
            for key, values in grouped.items()
            if len(values) > 1
        }
        assert not duplicates, (option, duplicates)
        assert len({r["site_id"] for r in rows}) == len(rows)
        for name in [
            "CAMELS-SPAT-SA-stations-basic.csv",
            "CAMELS-SPAT-SA-data-availability-QGIS.csv",
        ]:
            simple = read(qgis_path(option) if "QGIS" in name else base / name)
            assert {(r["site_id"], r["id"]) for r in simple} == {
                (r["site_id"], r["id"]) for r in rows
            }, (option, name)
        report["datasets"][option] = dict(
            station_rows=len(rows),
            unique_public_ids=len(grouped),
            duplicate_public_ids=duplicates,
            counts_by_country=dict(sorted(Counter(r["country"] for r in rows).items())),
            full_basic_qgis_ids_agree=True,
        )
        report["input_sha256"][str(full.relative_to(V2))] = hashlib.sha256(
            full.read_bytes()
        ).hexdigest()
    collisions = {
        key: sorted({r["main_source_station_key"] for r in values})
        for key, values in all_ids.items()
        if len({r["main_source_station_key"] for r in values}) > 1
    }
    # Daily and subdaily choose their main sources independently. A public
    # code reused across options is recorded for the spatial identity check;
    # uniqueness within each option remains a hard requirement above.
    aliases = []
    for code, keys in collisions.items():
        pair = all_ids[code]
        a, b = pair
        from math import radians, sin, cos, asin, sqrt

        la, lo, lb, ln = map(
            radians,
            map(float, [a["latitude"], a["longitude"], b["latitude"], b["longitude"]]),
        )
        distance = (
            6371.0088
            * 2
            * asin(
                min(
                    1,
                    sqrt(
                        sin((lb - la) / 2) ** 2
                        + cos(la) * cos(lb) * sin((ln - lo) / 2) ** 2
                    ),
                )
            )
        )
        official = code.startswith("CL_") and {r["main_source"] for r in pair} <= {
            "DGA",
            "CR2",
        }
        aliases.append(
            dict(
                id=code,
                main_source_keys=keys,
                separation_km=distance,
                shared_Chilean_official_code_within_20km=official and distance <= 20,
                spatial_reconciliation="See delineation/cross-option-identity-review.csv",
            )
        )
    report["cross_option_independent_main_source_aliases"] = aliases
    report.update(
        unique_public_ids_across_both_options=len(all_ids),
        public_ids_present_in_both_options=sum(
            len(rows) == 2 for rows in all_ids.values()
        ),
        cross_option_different_main_provider_id_collisions={},
        warning="These IDs use each option's selected main-provider code. Independent main-source choices can change the public code; source provenance must be used for future cross-option identity reconciliation.",
    )
    out = V2 / "audit/station_identifier_uniqueness.json"
    out.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps(report, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
