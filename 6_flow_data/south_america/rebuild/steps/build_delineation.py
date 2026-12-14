#!/usr/bin/env python3
"""Build a spatial-only union of the final daily/subdaily basic station lists.

All v1/v2 inputs are read only. Reuse established v2 identities; do not introduce
new name-, distance- or KGE-based matches. No discharge products are combined.
"""

import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from config import PACKAGE, SUPPORT, WORK, PROJECT_ROOT, RAW_ROOT

from pathlib import Path
from collections import defaultdict, Counter
import csv
import gzip
import hashlib
import json
import math

OUT = WORK / "delineation"
OUT.mkdir(parents=True, exist_ok=True)
PROJECT = PROJECT_ROOT
V2 = WORK
csv.field_size_limit(50_000_000)


def read(path):
    op = gzip.open if path.suffix == ".gz" else open
    with op(path, "rt", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write(path, rows, fields=None):
    fields = fields or list(dict.fromkeys(k for r in rows for k in r))
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def packed(value):
    return json.dumps(value, ensure_ascii=False, separators=(",", ":"))


def tree_state():
    # Detect any writes to previous releases without hashing all observation bytes.
    return {
        os.path.relpath(p, PROJECT): (p.stat().st_size, p.stat().st_mtime_ns)
        for folder in [V2 / "stations"]
        for p in folder.rglob("*")
        if p.is_file()
    }


def basic_metadata(m):
    return dict(
        source_station_key=m["source_station_key"],
        source=m["source"],
        metadata_coordinate_conflict=m.get("metadata_coordinate_conflict", "False"),
        river=m.get("river", ""),
        original_station_code=m["station_code"],
        name=m["station_name"],
        country=m["country"],
        latitude=m.get("latitude", ""),
        longitude=m.get("longitude", ""),
        drainage_area_km2=m.get("drainage_area_km2", ""),
        reported_station_code=m.get("reported_station_code", ""),
        source_identifier_type=m.get("source_identifier_type", ""),
        ana_catalogue_id=m.get("ana_catalogue_id", ""),
        coordinate_variants_json=m.get("coordinate_variants_json", "[]"),
        coordinate_source=m.get("coordinate_source", ""),
        coordinate_datum=m.get("coordinate_datum", ""),
        coordinate_recovery_status=m.get("coordinate_recovery_status", ""),
        coordinate_recovery_spatial_review_required=m.get(
            "coordinate_recovery_spatial_review_required", ""
        ),
        recovered_source_coordinates_json=m.get(
            "recovered_source_coordinates_json", "[]"
        ),
    )


def rank(row):
    return (
        -row["valid_days"],
        row["option"] != "daily",
        row["basic"]["id"],
        row["main_key"],
    )


def distance(a, b):
    lat1, lon1, lat2, lon2 = map(math.radians, [a[0], a[1], b[0], b[1]])
    return 12742.0176 * math.asin(
        min(
            1,
            math.sqrt(
                math.sin((lat2 - lat1) / 2) ** 2
                + math.cos(lat1) * math.cos(lat2) * math.sin((lon2 - lon1) / 2) ** 2
            ),
        )
    )


def main():
    before = tree_state()
    paths = []
    inputs = []
    protected = set()
    protected_decision_count = 0
    for option in ["daily", "subdaily"]:
        folder = V2 / "stations" / option
        basic_path = folder / "CAMELS-SPAT-SA-stations-basic.csv"
        full_path = folder / "CAMELS-SPAT-SA-stations.csv"
        decision_path = folder / "audit/manual_review_pair_decisions.csv"
        paths.extend([basic_path, full_path, decision_path])
        basic = {r["site_id"]: r for r in read(basic_path)}
        for row in read(full_path):
            b = basic.pop(row["site_id"])
            assert b["id"] == row["id"] and b["country"] == row["country"]
            inputs.append(
                dict(
                    option=option,
                    basic=b,
                    main_key=row["main_source_station_key"],
                    keys=set(json.loads(row["confirmed_source_station_keys_json"])),
                    metadata=[
                        basic_metadata(m)
                        for m in [json.loads(row["main_metadata_json"])]
                        + json.loads(row["absorbed_station_metadata_json"])
                    ],
                    valid_days=int(row["valid_measurement_days"]),
                )
            )
        assert not basic
        for decision in read(decision_path):
            if decision["decision"] == "keep_separate":
                protected_decision_count += 1
                protected.add(
                    tuple(
                        sorted(
                            [
                                decision["left_source_station_key"],
                                decision["right_source_station_key"],
                            ]
                        )
                    )
                )
    input_hashes = {os.path.relpath(p, PROJECT): sha(p) for p in paths}
    parent = list(range(len(inputs)))

    def root(i):
        while i != parent[i]:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    bykey = defaultdict(list)
    for i, row in enumerate(inputs):
        for key in row["keys"]:
            bykey[key].append(i)
    pair_evidence = defaultdict(set)
    for key, indexes in bykey.items():
        for n, a in enumerate(indexes):
            for b in indexes[n + 1 :]:
                assert inputs[a]["option"] != inputs[b]["option"]
                pair_evidence[tuple(sorted([a, b]))].add(key)
    # Reuse earlier identities first. Only newly admitted DGA subdaily gauges
    # can add a new cross-option official-ID link; no Q values are combined.
    official_links = {}
    unresolved_links = []
    daily_by_code = defaultdict(list)
    for i, item in enumerate(inputs):
        if item["option"] != "daily":
            continue
        for m in item["metadata"]:
            if m["source"] in {"DGA", "CR2"} and m["country"] == "Chile":
                value = m["original_station_code"].lstrip("0") or "0"
                if (i, m) not in daily_by_code[value]:
                    daily_by_code[value].append((i, m))
    for b, item in enumerate(inputs):
        if item["option"] != "subdaily" or item["basic"]["main_source"] != "DGA":
            continue
        for sub in item["metadata"]:
            if sub["source"] != "DGA":
                continue
            code = sub["original_station_code"].lstrip("0") or "0"
            for a, daily_m in daily_by_code.get(code, []):
                pair = tuple(sorted([a, b]))
                if pair in pair_evidence:
                    continue
                km = distance(
                    (float(sub["latitude"]), float(sub["longitude"])),
                    (float(daily_m["latitude"]), float(daily_m["longitude"])),
                )
                merged_keys = inputs[a]["keys"] | inputs[b]["keys"]
                providers = defaultdict(set)
                for m in inputs[a]["metadata"] + inputs[b]["metadata"]:
                    providers[m["source"]].add(m["original_station_code"])
                reason = ""
                if km > 20:
                    reason = "Matching DGA national ID but independent coordinates exceed 20 km"
                elif any(x in merged_keys and y in merged_keys for x, y in protected):
                    reason = "Protected keep-separate review decision"
                elif any(len(v) > 1 for v in providers.values()):
                    reason = "Would join different IDs within one provider"
                elif any(
                    str(m.get("metadata_coordinate_conflict", "")).lower() == "true"
                    for m in inputs[a]["metadata"] + inputs[b]["metadata"]
                ):
                    reason = "Original coordinate metadata conflict"
                else:
                    for m in inputs[a]["metadata"]:
                        dd = distance(
                            (float(sub["latitude"]), float(sub["longitude"])),
                            (float(m["latitude"]), float(m["longitude"])),
                        )
                        if dd > 20:
                            reason = (
                                "Whole-group independent-coordinate check exceeds 20 km"
                            )
                            break
                link = dict(
                    daily_id=inputs[a]["basic"]["id"],
                    subdaily_id=inputs[b]["basic"]["id"],
                    daily_source_station_key=daily_m["source_station_key"],
                    subdaily_source_station_key=sub["source_station_key"],
                    national_coding_system="CL_DGA",
                    national_id=sub["original_station_code"],
                    distance_km=km,
                )
                if reason:
                    unresolved_links.append(dict(link, reason=reason))
                else:
                    pair_evidence[pair].add(
                        "official:CL_DGA:" + code + ":coordinates_within_20km"
                    )
                    official_links[pair] = link
    reserved = {
        k: set(v)
        for k, v in json.loads(
            (SUPPORT / "reserved_outlet_ids.json").read_text()
        ).items()
    }
    same_public_id = 0
    cross_source_links = 0
    for (a, b), keys in sorted(pair_evidence.items()):
        aa, bb = inputs[a], inputs[b]
        joined_keys = aa["keys"] | bb["keys"]
        assert not any(x in joined_keys and y in joined_keys for x, y in protected)
        providers = defaultdict(set)
        for metadata in aa["metadata"] + bb["metadata"]:
            providers[metadata["source"]].add(metadata["original_station_code"])
        assert all(len(values) == 1 for values in providers.values()), (
            aa["basic"]["id"],
            bb["basic"]["id"],
        )
        if aa["basic"]["id"] == bb["basic"]["id"] and aa["main_key"] == bb["main_key"]:
            same_public_id += 1
        else:
            cross_source_links += 1
        parent[root(b)] = root(a)
    groups = defaultdict(list)
    for i, row in enumerate(inputs):
        groups[root(i)].append(i)
    output = []
    removed = []
    crosswalk = []
    metadata_choices = Counter()
    different_positions = 0
    for members in groups.values():
        options = [inputs[i]["option"] for i in members]
        # Never bridge two distinct rows in the same independent v2 catalogue.
        assert len(options) == len(set(options))
        ordered = sorted(members, key=lambda i: rank(inputs[i]))
        main = inputs[ordered[0]]
        basic = main["basic"]
        station_id = basic["id"]
        group_keys = set().union(*(inputs[i]["keys"] for i in ordered))
        if station_id in reserved and not group_keys.intersection(reserved[station_id]):
            station_id = (
                station_id.split("_", 1)[0]
                + "_"
                + basic["main_source"]
                + "_"
                + basic["original_station_code"]
            )
        alternatives = [inputs[i] for i in ordered[1:]]
        metadata_choices[main["option"]] += 1
        merged_basic = [
            dict(
                r["basic"],
                dataset_option=r["option"],
                main_source_station_key=r["main_key"],
            )
            for r in alternatives
        ]
        allmeta = {}
        for i in ordered:
            row = inputs[i]
            for metadata in row["metadata"]:
                key = packed(metadata)
                if key not in allmeta:
                    allmeta[key] = dict(metadata, dataset_options=[], v3_site_ids=[])
                item = allmeta[key]
                if row["option"] not in item["dataset_options"]:
                    item["dataset_options"].append(row["option"])
                if row["basic"]["site_id"] not in item["v3_site_ids"]:
                    item["v3_site_ids"].append(row["basic"]["site_id"])
        absorbed = [
            m for m in allmeta.values() if m["source_station_key"] != main["main_key"]
        ]
        positions = []
        areas = []
        seen_positions = set()
        seen_areas = set()
        for m in allmeta.values():
            reported = [[m["latitude"], m["longitude"]]] + json.loads(
                m["coordinate_variants_json"] or "[]"
            )
            reported += [
                [c["latitude"], c["longitude"]]
                for c in json.loads(m.get("recovered_source_coordinates_json") or "[]")
            ]
            for lat, lon in reported:
                if lat in ["", None] or lon in ["", None]:
                    continue
                lat, lon = float(lat), float(lon)
                assert (
                    math.isfinite(lat)
                    and math.isfinite(lon)
                    and -90 <= lat <= 90
                    and -180 <= lon <= 180
                )
                signature = (m["source_station_key"], lat, lon)
                if signature not in seen_positions:
                    positions.append(
                        dict(
                            source_station_key=m["source_station_key"],
                            source=m["source"],
                            original_station_code=m["original_station_code"],
                            name=m["name"],
                            latitude=lat,
                            longitude=lon,
                            coordinate_datum=m.get("coordinate_datum", ""),
                            coordinate_source=m.get("coordinate_source", ""),
                            coordinate_recovery_status=m.get(
                                "coordinate_recovery_status", ""
                            ),
                        )
                    )
                    seen_positions.add(signature)
            value = m["drainage_area_km2"]
            if value not in ["", None]:
                signature = (m["source_station_key"], str(value))
                if signature not in seen_areas:
                    areas.append(
                        dict(
                            source_station_key=m["source_station_key"],
                            source=m["source"],
                            drainage_area_km2=value,
                        )
                    )
                    seen_areas.add(signature)
        separation = max(
            (
                distance(
                    (float(basic["latitude"]), float(basic["longitude"])),
                    (float(r["basic"]["latitude"]), float(r["basic"]["longitude"])),
                )
                for r in alternatives
            ),
            default=0,
        )
        different_positions += int(separation > 0.000001)
        evidence = sorted(
            set().union(
                *(
                    pair_evidence.get(tuple(sorted([a, b])), set())
                    for a in members
                    for b in members
                    if a != b
                )
            )
        )
        basis = (
            "Same public ID and same provider station identity"
            if alternatives
            and all(r["main_key"] == main["main_key"] for r in alternatives)
            else (
                "Shared source identity confirmed/absorbed in the independent v3 catalogues"
                if alternatives
                else "Only one qualifying v3 row"
            )
        )
        new_links = [
            v for pair, v in official_links.items() if set(pair) <= set(members)
        ]
        if new_links:
            basis = "Shared DGA national ID with independent coordinates within 20 km; different provider IDs protected"
        evidence = [value for value in evidence if not value.startswith("official:")]
        row = dict(
            site_id=station_id,
            latitude=basic["latitude"],
            longitude=basic["longitude"],
            name=basic["name"],
            country=basic["country"],
            main_source=basic["main_source"],
            drainage_area_km2=basic["drainage_area_km2"],
            original_station_code=basic["original_station_code"],
            reported_station_code=basic["reported_station_code"],
            source_identifier_type=basic["source_identifier_type"],
            ana_catalogue_id=basic["ana_catalogue_id"],
            coordinate_source=basic.get("coordinate_source", ""),
            coordinate_datum=basic.get("coordinate_datum", ""),
            coordinate_recovery_status=basic.get("coordinate_recovery_status", ""),
            coordinate_recovery_spatial_review_required=basic.get(
                "coordinate_recovery_spatial_review_required", ""
            ),
            recovered_coordinate_max_separation_km=basic.get(
                "recovered_coordinate_max_separation_km", ""
            ),
            recovered_source_coordinates_json=basic.get(
                "recovered_source_coordinates_json", ""
            ),
            coordinate_recovery_version=basic.get("coordinate_recovery_version", ""),
            dataset_options=";".join(sorted(options)),
            main_metadata_dataset=main["option"],
            main_timesteps_available=basic["timesteps_available"],
            v3_site_id=basic["site_id"],
            main_source_station_key=main["main_key"],
            merged_row_count=len(alternatives),
            merged_ids=";".join(r["basic"]["id"] for r in alternatives),
            merged_sources=";".join(
                sorted({r["basic"]["main_source"] for r in alternatives})
            ),
            merged_names=";".join(
                dict.fromkeys(r["basic"]["name"] for r in alternatives)
            ),
            merged_v3_site_ids=";".join(r["basic"]["site_id"] for r in alternatives),
            merged_latitudes=";".join(r["basic"]["latitude"] for r in alternatives),
            merged_longitudes=";".join(r["basic"]["longitude"] for r in alternatives),
            merged_drainage_areas_km2=";".join(
                r["basic"]["drainage_area_km2"] for r in alternatives
            ),
            merged_original_station_codes=";".join(
                r["basic"]["original_station_code"] for r in alternatives
            ),
            merged_basic_metadata_json=packed(merged_basic),
            duplicate_match_basis=basis,
            shared_confirmed_source_keys_json=packed(evidence),
            merged_main_positions_differ=separation > 0.000001,
            merged_main_position_max_distance_km=round(separation, 6),
            absorbed_sources=";".join(sorted({m["source"] for m in absorbed})),
            absorbed_names=";".join(m["name"] for m in absorbed),
            absorbed_original_station_codes=";".join(
                m["original_station_code"] for m in absorbed
            ),
            absorbed_latitudes=";".join(str(m["latitude"]) for m in absorbed),
            absorbed_longitudes=";".join(str(m["longitude"]) for m in absorbed),
            absorbed_drainage_areas_km2=";".join(
                str(m["drainage_area_km2"]) for m in absorbed
            ),
            absorbed_basic_metadata_json=packed(absorbed),
            coordinate_candidates_json=packed(positions),
            drainage_area_candidates_json=packed(areas),
        )
        row["official_identifier_links_json"] = packed(new_links)
        row["original_option_public_id"] = basic["id"]
        output.append(row)
        for i in ordered:
            old = inputs[i]
            retained = i == ordered[0]
            crosswalk.append(
                dict(
                    dataset_option=old["option"],
                    v3_id=old["basic"]["id"],
                    v3_site_id=old["basic"]["site_id"],
                    source_station_key=old["main_key"],
                    delineation_site_id=station_id,
                    metadata_row_retained=retained,
                    duplicate_match_basis=basis,
                )
            )
            if not retained:
                removed.append(
                    dict(
                        old["basic"],
                        dataset_option=old["option"],
                        main_source_station_key=old["main_key"],
                        retained_delineation_site_id=station_id,
                        retained_main_source=basic["main_source"],
                        retained_metadata_dataset=main["option"],
                        duplicate_match_basis=basis,
                        shared_confirmed_source_keys_json=packed(evidence),
                        representative_selection="More valid measured dates; daily wins an equal-count tie; stable provider key",
                    )
                )
    output.sort(key=lambda r: (r["country"], r["site_id"]))
    assert len({r["site_id"] for r in output}) == len(output)
    assert len(output) + len(removed) == len(inputs)
    assert len(crosswalk) == len(inputs)
    assert len({(r["dataset_option"], r["v3_site_id"]) for r in crosswalk}) == len(
        inputs
    )
    assert (
        next(r for r in output if r["site_id"] == "AR_8090")["country"] == "Argentina"
    )
    write(OUT / "CAMELS-SPAT-SA-stations-for-delineation.csv", output)
    fields = list(output[0])
    real_fields = {
        "latitude",
        "longitude",
        "drainage_area_km2",
        "merged_main_position_max_distance_km",
        "recovered_coordinate_max_separation_km",
    }
    (OUT / "CAMELS-SPAT-SA-stations-for-delineation.csvt").write_text(
        ",".join(
            '"'
            + (
                "Real"
                if field in real_fields
                else "Integer" if field == "merged_row_count" else "String"
            )
            + '"'
            for field in fields
        )
        + "\n"
    )
    basic_fields = [
        "site_id",
        "latitude",
        "longitude",
        "name",
        "country",
        "main_source",
        "drainage_area_km2",
    ]
    write(
        OUT / "CAMELS-SPAT-SA-stations-basic_v3.csv",
        [{k: r[k] for k in basic_fields} for r in output],
        fields=basic_fields,
    )
    (OUT / "CAMELS-SPAT-SA-stations-basic_v3.csvt").write_text(
        '"String","Real","Real","String","String","String","Real"\n'
    )
    write(
        OUT / "cross-option-official-id-links.csv",
        list(official_links.values()),
        fields=[
            "daily_id",
            "subdaily_id",
            "daily_source_station_key",
            "subdaily_source_station_key",
            "national_coding_system",
            "national_id",
            "distance_km",
        ],
    )
    write(
        OUT / "cross-option-identity-review.csv",
        unresolved_links,
        fields=[
            "daily_id",
            "subdaily_id",
            "daily_source_station_key",
            "subdaily_source_station_key",
            "national_coding_system",
            "national_id",
            "distance_km",
            "reason",
        ],
    )
    write(OUT / "duplicates-removed.csv", removed)
    write(OUT / "v3-to-delineation-crosswalk.csv", crosswalk)
    country_counts = Counter(r["country"] for r in output)
    write(
        OUT / "station-counts-by-country.csv",
        [dict(country=c, stations=n) for c, n in sorted(country_counts.items())],
    )
    assert all(sha(PROJECT / name) == digest for name, digest in input_hashes.items())
    assert tree_state() == before, "v1/v2 must remain unchanged"
    report = dict(
        passed=True,
        input_rows=len(inputs),
        input_rows_by_dataset=dict(Counter(r["option"] for r in inputs)),
        delineation_stations=len(output),
        duplicate_input_rows_removed=len(removed),
        same_public_id_pairs=same_public_id,
        additional_previously_confirmed_cross_source_pairs=cross_source_links,
        groups_with_both_datasets=sum(
            r["dataset_options"] == "daily;subdaily" for r in output
        ),
        groups_with_different_input_main_coordinates=different_positions,
        main_metadata_selected_from=dict(metadata_choices),
        protected_keep_separate_pairs=len(protected),
        protected_keep_separate_decisions=protected_decision_count,
        different_ids_within_same_provider_never_joined=True,
        input_row_conservation_checked=True,
        unique_output_ids=True,
        every_input_row_mapped_once=True,
        all_main_and_absorbed_basic_coordinates_preserved=True,
        station_counts_by_country=dict(sorted(country_counts.items())),
        v1_and_v2_files_unchanged=True,
        input_sha256=input_hashes,
        new_name_only_or_kge_only_matches_performed=False,
        new_DGA_official_ID_cross_option_links=len(official_links),
        pending_cross_option_identity_pairs=len(unresolved_links),
        streamflow_records_merged=False,
        purpose="Catchment delineation only",
        public_delineation_id_column="site_id",
        internal_v3_id_column="v3_site_id",
        output_sha256={
            name: sha(OUT / name)
            for name in [
                "CAMELS-SPAT-SA-stations-for-delineation.csv",
                "CAMELS-SPAT-SA-stations-basic_v3.csv",
                "CAMELS-SPAT-SA-stations-basic_v3.csvt",
                "duplicates-removed.csv",
                "v3-to-delineation-crosswalk.csv",
                "station-counts-by-country.csv",
            ]
        },
    )
    (OUT / "build-audit.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n"
    )
    print(json.dumps(report, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
