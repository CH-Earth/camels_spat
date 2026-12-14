#!/usr/bin/env python3
"""Apply exported human choices after automatic deduplication, independently by timestep.

The frozen automatic catalogue makes standalone reruns idempotent. Full rebuilds
refresh that baseline only after the automatic resolver, then replay the pinned
exports. Provider/official-ID protections, original products and metadata remain
mandatory; human decisions can resolve the remaining metadata disagreements.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from config import PACKAGE, SUPPORT, WORK, PROJECT_ROOT, RAW_ROOT

from pathlib import Path
from collections import Counter
from itertools import combinations
import argparse, base64, csv, gzip, hashlib, json, os, re, shutil, sys

PROJECT = PROJECT_ROOT
V2 = WORK
sys.path.insert(0, str(PACKAGE / "src"))
csv.field_size_limit(50000000)


def read(p):
    if not p.exists():
        return []
    with p.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def jt(x):
    return json.dumps(x, ensure_ascii=False, separators=(",", ":"), allow_nan=False)


def truth(v):
    return v is True or str(v).lower() == "true"


def typed(r):
    r = dict(r)
    for k, v in r.items():
        if v in ("True", "False"):
            r[k] = v == "True"
        elif k.startswith(("kge_", "overlap_", "distance_")) or k == "name_similarity":
            if v == "" and k in ("kge_2009_min", "distance_km"):
                r[k] = None
            elif isinstance(v, str) and v:
                try:
                    r[k] = float(v)
                except ValueError:
                    pass
    return r


def main(dataset, choices=None, refresh=False, check_only=False):
    base = V2 / "stations" / dataset
    cat = base / "work/station_catalogue"
    root = V2 / "inputs/manual_review" / dataset
    pinned = root / "source-choices.csv"
    frozen_path = root / "automatic_state.json.gz"
    if choices:
        p = Path(choices).resolve()
        assert p.is_file(), p
        root.mkdir(parents=True, exist_ok=True)
        archive = root / "exports" / (sha(p) + ".csv")
        archive.parent.mkdir(exist_ok=True)
        if not archive.exists():
            shutil.copy2(p, archive)
        if p != pinned.resolve():
            shutil.copy2(p, pinned)
    if not pinned.exists():
        print(dataset, "No pinned manual export; automatic catalogue retained")
        return
    exported = read(pinned)
    current_index = {
        r["series_id"]: r
        for r in read(V2 / "timeseries" / dataset / "series_index.csv")
    }
    migrated = (V2 / "audit/peru_identity_correction_summary.json").exists()
    assert exported and all(r["dataset_option"] == dataset for r in exported)
    sourcefile = (
        base / "work/filtered_station_tables/stations_filtered_before_duplicates.csv"
    )
    if not frozen_path.exists() or refresh:
        stations = read(base / "CAMELS-SPAT-SA-stations.csv")
        assert not any(
            truth(r.get("manual_review_applied", "")) for r in stations
        ), "Refresh only after automatic deduplication"
        payload = {"dataset": dataset}
        if not migrated:
            html = (V2 / "review" / dataset / "index.html").read_text()
            packed = re.search(
                r'type="application/octet-stream">(.*?)</script>', html, re.S
            ).group(1)
            payload = json.loads(gzip.decompress(base64.b64decode(packed)))
        state = dict(
            dataset=dataset,
            filtered_sha256=sha(sourcefile),
            stations=stations,
            tables={p.stem: read(p) for p in cat.glob("*.csv")},
            summary=json.loads((cat / "support/summary.json").read_text()),
            validation=json.loads((cat / "support/validation.json").read_text()),
            review_payload=payload,
        )
        if migrated:
            from peru_review_migration import prepare

            exported, current_index = prepare(
                V2, dataset, state, read(sourcefile), current_index
            )
        frozen_path.write_bytes(gzip.compress(jt(state).encode(), mtime=0))
    frozen = json.loads(gzip.decompress(frozen_path.read_bytes()))
    assert frozen["dataset"] == dataset and frozen["filtered_sha256"] == sha(sourcefile)
    if migrated and not refresh:
        exported = read(root / "resolved_peru_source_choices.csv")
        for r in exported:
            if r.get("choice_status") == "chosen":
                # Recreate deterministic product IDs without requiring the old identity index.
                from peru_review_migration import prepare

                exported, current_index = prepare(
                    V2, dataset, frozen, read(sourcefile), current_index
                )
                frozen_path.write_bytes(gzip.compress(jt(frozen).encode(), mtime=0))
                break
    payload = frozen["review_payload"]
    assert {r["dataset_fingerprint"] for r in exported} == {
        payload["fingerprint"]
    }, "Export does not match the preserved review"
    baseline = {r["candidate_id"]: r for r in frozen["stations"]}
    nominations = frozen["tables"]["duplicate_candidates_for_review"]
    by_pair_id = {
        hashlib.sha256(p["source_pair_key"].encode()).hexdigest()[:20]: p
        for p in nominations
    }
    assert set(by_pair_id) == {p["id"] for p in payload["pairs"]}
    decisions = {}
    for r in exported:
        assert r["choice_status"] in (
            "chosen",
            "keep_separate",
            "pending",
            "blocked_by_existing_choice",
        )
        for d in json.loads(r["pair_decisions_json"]):
            assert d["pair_id"] in by_pair_id and d["decision"] in (
                "merge",
                "keep_separate",
                "pending",
            )
            if d["pair_id"] in decisions:
                assert decisions[d["pair_id"]] == d, "Conflicting exported decisions"
            decisions[d["pair_id"]] = d
    assert set(decisions) == set(by_pair_id), "Export omits reviewed pairs"
    os.environ["CAMELS_RELEASE_DIR"] = str(base)
    os.environ["CAMELS_DATA_ROOT"] = str(RAW_ROOT)
    sys.path.insert(0, str(PACKAGE / "src/station_pipeline"))
    import deduplicate_filtered_stations as engine
    from identify_station_duplicates import Groups
    from resolve_same_provider_local import protected
    from table_io import save_verified_csv

    rows0 = read(sourcefile)
    rows = {r["source_station_key"]: r for r in rows0}
    print(
        dataset,
        "Checking original metadata for",
        len(rows),
        "eligible sources",
        flush=True,
    )
    context, _, _ = engine.identity_context(rows0)
    groups = Groups(rows)
    source_to_old = {}
    for gid, r in baseline.items():
        keys = json.loads(r["confirmed_source_station_keys_json"])
        for k in keys:
            source_to_old[k] = gid
            groups.link(keys[0], k)
    for pid, d in decisions.items():
        if d["decision"] != "merge":
            continue
        p = by_pair_id[pid]
        a, b = p["left_source_station_key"], p["right_source_station_key"]
        groups.link(a, b)
    for members in groups.members.values():
        assert not protected(members, rows, context), "Protected IDs cannot be joined"
    component = {k: tuple(sorted(m)) for m in groups.members.values() for k in m}
    for pid, d in decisions.items():
        p = by_pair_id[pid]
        if d["decision"] == "keep_separate":
            assert (
                component[p["left_source_station_key"]]
                != component[p["right_source_station_key"]]
            ), "A merge chain contradicts a keep-separate decision"
    if "product_hashes" not in frozen:
        frozen["product_hashes"] = {
            r["series_id"]: r["sha256"]
            for r in read(V2 / "timeseries" / dataset / "series_index.csv")
        }
        frozen_path.write_bytes(gzip.compress(jt(frozen).encode(), mtime=0))
    index = current_index
    selected = {}
    for r in exported:
        if r["choice_status"] != "chosen":
            continue
        mk, sid = r["main_source_station_key"], r["series_id"]
        assert mk in rows and r["metadata_source_station_key"] == mk
        assert (
            sid in index
            and index[sid]["source_station_key"] == mk
            and index[sid]["timestep"] == dataset
        )
        old_ids = json.loads(r["identity_node_ids_json"])
        expected = {
            k
            for gid in old_ids
            for k in json.loads(baseline[gid]["confirmed_source_station_keys_json"])
        }
        assert set(component[mk]) == expected
        if component[mk] in selected:
            assert selected[component[mk]]["series_id"] == sid
        selected[component[mk]] = r
    for pid, d in decisions.items():
        if d["decision"] == "merge":
            c = component[by_pair_id[pid]["left_source_station_key"]]
            assert (
                c in selected
                and selected[c]["main_source_station_key"] == d["main_source_key"]
            )
    pairs = {
        tuple(
            sorted((r["left_source_station_key"], r["right_source_station_key"]))
        ): typed(r)
        for r in frozen["tables"]["duplicate_pair_evidence"]
    }
    manually_joined = set()
    for members in groups.members.values():
        for a, b in combinations(sorted(members), 2):
            if source_to_old[a] == source_to_old[b]:
                continue
            k = (a, b)
            p = pairs.setdefault(k, engine.pair_metadata(a, b, rows, context))
            p["automatic_pair_qualified_before_manual_review"] = p.get(
                "pair_auto_qualified", False
            )
            p["manual_original_blocking_reasons_json"] = p["blocking_reasons_json"]
            p["matching_routes_json"] = jt(
                sorted(
                    set(
                        json.loads(p["matching_routes_json"])
                        + ["manual_review_confirmed"]
                    )
                )
            )
            p["manual_review_confirmed"] = True
            p["pair_auto_qualified"] = (
                True  # Catalogue assembler requires a confirmed identity, including manual confirmation.
            )
            manually_joined.add(k)
    old_main = {
        tuple(sorted(json.loads(r["confirmed_source_station_keys_json"]))): r[
            "main_source_station_key"
        ]
        for r in baseline.values()
    }
    preferred = engine.preferred_main
    engine.get_manual = lambda: {}
    engine.preferred_main = lambda records: (
        rows[
            selected[tuple(sorted(r["source_station_key"] for r in records))][
                "main_source_station_key"
            ]
        ]
        if tuple(sorted(r["source_station_key"] for r in records)) in selected
        else (
            rows[old_main[tuple(sorted(r["source_station_key"] for r in records))]]
            if tuple(sorted(r["source_station_key"] for r in records)) in old_main
            else preferred(records)
        )
    )
    made, removed, ids, mains, snapshots = engine.make_catalogue(
        rows, context, groups, pairs
    )
    outcomes = []
    associations = {}
    for pid, d in sorted(decisions.items()):
        p = by_pair_id[pid]
        a, b = p["left_source_station_key"], p["right_source_station_key"]
        out = dict(
            dataset_option=dataset,
            pair_id=pid,
            left_source_station_key=a,
            right_source_station_key=b,
            decision=d["decision"],
            main_source_station_key=d.get("main_source_key", ""),
            notes=d.get("notes", ""),
            reviewer=d.get("reviewer", ""),
            reviewed_at=d.get("reviewed_at", ""),
            decision_basis=d.get("decision_basis", ""),
            left_previous_candidate_id=source_to_old[a],
            right_previous_candidate_id=source_to_old[b],
            left_candidate_id=ids[a],
            right_candidate_id=ids[b],
            applied=d["decision"] != "pending",
        )
        outcomes.append(out)
        for gid in {ids[a], ids[b]}:
            associations.setdefault(gid, []).append(out)
        pair = pairs[tuple(sorted((a, b)))]
        pair.update(
            manual_review_decision=d["decision"],
            manual_review_notes=d.get("notes", ""),
            manual_reviewed_at=d.get("reviewed_at", ""),
            manual_main_source_key=d.get("main_source_key", ""),
            left_candidate_id=ids[a],
            right_candidate_id=ids[b],
            review_required=d["decision"] == "pending",
            confirmed_same_group=ids[a] == ids[b],
        )
    stations = []
    changes = []
    for new in made:
        gid = new["candidate_id"]
        keys = tuple(json.loads(new["confirmed_source_station_keys_json"]))
        r = dict(baseline[gid]) if gid in baseline and keys not in selected else new
        active = [o for o in associations.get(gid, []) if o["applied"]]
        if active:
            r.update(
                manual_review_applied=True,
                manual_review_decisions_json=jt(active),
                manual_review_input_sha256=sha(pinned),
                manual_review_dataset=dataset,
            )
            if keys in selected:
                choice = selected[keys]
                mk = choice["main_source_station_key"]
                sid = choice["series_id"]
                r.update(
                    review_decision="Confirmed duplicate",
                    review_selected_source_key=mk,
                    review_selected_series_id=sid,
                    review_selected_product=index[sid]["product"],
                    review_selected_timeseries_path=index[sid]["path"],
                    review_notes=choice.get("notes", ""),
                    reviewed_by=choice.get("reviewer", ""),
                    reviewed_date=choice.get("reviewed_at", ""),
                    main_source_selection="Explicit human source and product choice from the independent review",
                    manual_prior_candidate_ids_json=jt(
                        sorted({source_to_old[k] for k in keys})
                    ),
                    manual_chosen_product_valid_measured_dates=int(
                        index[sid]["valid_measured_dates"]
                    ),
                    manual_availability_basis="Selected provider/timestep measured-date union; clicked product preserved explicitly; no dates pooled across providers",
                )
                # Metadata follow the chosen provider; alternatives stay in the absorbed columns.
                for field in (
                    "station_name",
                    "country",
                    "river",
                    "latitude",
                    "longitude",
                ):
                    r[field] = rows[mk][field]
                for field in (
                    "name_source_station_key",
                    "country_source_station_key",
                    "river_source_station_key",
                    "coordinate_source_station_key",
                ):
                    r[field] = mk
                own_areas = [a for a in context[mk]["areas"] if a["unit"] == "km2"]
                own_reported = [a for a in own_areas if a["kind"] == "reported"]
                area = next(iter(own_reported or own_areas), None)
                r.update(
                    drainage_area_km2=area["value"] if area else "",
                    drainage_area_reference_type=area["kind"] if area else "",
                    drainage_area_source_station_key=mk if area else "",
                    drainage_area_source_field=area["field"] if area else "",
                    drainage_area_source_path=area["path"] if area else "",
                    area_missing_confirmed_km2=area is None,
                )
                header = json.loads(r["main_timeseries_header_json"])
                for field in (
                    "station_name",
                    "country",
                    "river",
                    "latitude",
                    "longitude",
                    "drainage_area_km2",
                    "name_source_station_key",
                    "country_source_station_key",
                    "river_source_station_key",
                    "coordinate_source_station_key",
                    "drainage_area_source_station_key",
                ):
                    header[field] = r[field]
                header.update(
                    selected_series_id=sid,
                    selected_product=index[sid]["product"],
                    selected_timeseries_path=index[sid]["path"],
                    manual_review_applied=True,
                )
                r["main_timeseries_header_json"] = jt(header)
                changes.append(
                    dict(
                        candidate_id=gid,
                        main_source_station_key=mk,
                        main_source=r["main_source"],
                        selected_series_id=sid,
                        selected_product=index[sid]["product"],
                        previous_candidate_ids_json=r[
                            "manual_prior_candidate_ids_json"
                        ],
                        absorbed_source_station_keys_json=r[
                            "absorbed_source_station_keys_json"
                        ],
                        selected_source_valid_dates=r["valid_measurement_days"],
                        clicked_product_valid_dates=index[sid]["valid_measured_dates"],
                    )
                )
            else:
                r["review_decision"] = "Keep separate"
        r["coordinate_conflict"] = truth(r["coordinate_conflict"])
        r["source_record_count"] = int(r["source_record_count"])
        stations.append(r)
    remaining = []
    for pid, p in by_pair_id.items():
        if decisions[pid]["decision"] != "pending":
            continue
        p = typed(p)
        p.update(
            left_candidate_id=ids[p["left_source_station_key"]],
            right_candidate_id=ids[p["right_source_station_key"]],
        )
        remaining.append(p)
    clusters = engine.review_groups(stations, remaining)
    old_removed = {
        r["source_station_key"]: r for r in frozen["tables"]["duplicates_removed"]
    }
    for i, r in enumerate(removed):
        k = r["source_station_key"]
        pair = pairs[tuple(json.loads(r["direct_main_pair_key"]))]
        extra = old_removed.get(k, {})
        removed[i] = r = dict(extra, **r)
        for field in (
            "kge_status",
            "kge_2009_min",
            "kge_adequate_overlap",
            "overlap_days",
        ):
            r[field] = pair.get(field, "")
        if r["candidate_id"] in associations and any(
            x["decision"] == "merge" for x in associations[r["candidate_id"]]
        ):
            r.update(
                removal_reason="Manually confirmed duplicate; explicit chosen source retained; all metadata and products preserved",
                manually_confirmed_duplicate=True,
                manual_review_decisions_json=jt(associations[r["candidate_id"]]),
            )
    pending_ids = {p[s + "_candidate_id"] for p in remaining for s in ("left", "right")}
    locations = {
        r["candidate_id"] for r in stations if truth(r["location_review_required"])
    }
    all_review = pending_ids | locations
    counts = [
        dict(
            country=c,
            input_source_records=sum(r["country"] == c for r in rows0),
            deduplicated_station_entries=sum(r["country"] == c for r in stations),
            absorbed_source_records=sum(r["country"] == c for r in removed),
            stations_with_identity_review=sum(
                r["country"] == c and r["candidate_id"] in pending_ids for r in stations
            ),
            stations_with_location_review=sum(
                r["country"] == c and r["candidate_id"] in locations for r in stations
            ),
            stations_in_review_table=sum(
                r["country"] == c and r["candidate_id"] in all_review for r in stations
            ),
            source_coordinate_filter_applied_before_matching=True,
        )
        for c in sorted({r["country"] for r in rows0})
    ]
    decision_counts = Counter(d["decision"] for d in decisions.values())
    report = dict(
        passed=True,
        dataset_option=dataset,
        policy="explicit_exported_human_choices_v1",
        peru_identity_migration=migrated,
        original_review_decisions_preserved=migrated,
        normalized_choices_file=(
            str((root / "resolved_peru_source_choices.csv").relative_to(V2))
            if migrated
            else ""
        ),
        input_file=str(pinned.relative_to(V2)),
        input_sha256=sha(pinned),
        baseline_file=str(frozen_path.relative_to(V2)),
        before_stations=len(baseline),
        after_stations=len(stations),
        station_identity_reductions=len(baseline) - len(stations),
        pair_decisions=dict(decision_counts),
        pending_comparisons=len(remaining),
        main_source_choices=len(changes),
        absorbed_source_records=len(removed),
        source_records=len(rows),
        all_provider_and_official_id_protections_passed=True,
        all_original_products_and_metadata_preserved=True,
        availability_sources_unchanged=True,
        selected_product_choices_preserved=True,
        different_timestep_decisions_not_reused=True,
        station_location_reviews_remaining=len(locations),
        discharge_values_unchanged=True,
    )
    # Independent conservation and selection checks before any output mutation.
    assert len(stations) + len(removed) == len(rows)
    seen = set()
    for r in stations:
        keys = set(json.loads(r["confirmed_source_station_keys_json"]))
        mk = r["main_source_station_key"]
        assert mk in keys and not seen & keys
        seen |= keys
        assert not protected(keys, rows, context)
        assert json.loads(r["main_metadata_json"]) == snapshots[mk]
        assert int(r["valid_measurement_days"]) == int(
            rows[mk]["valid_measurement_days"]
        )
        assert {
            m["source_station_key"]
            for m in json.loads(r["absorbed_station_metadata_json"])
        } == keys - {mk}
        for m in json.loads(r["absorbed_station_metadata_json"]):
            assert m == snapshots[m["source_station_key"]]
        assert len(json.loads(r["all_source_products_json"])) == sum(
            len(json.loads(rows[k]["series_definitions_json"])) for k in keys
        )
    assert seen == set(rows)
    assert len(stations) == len(baseline) - sum(
        len({source_to_old[k] for k in keys}) - 1 for keys in selected
    )
    print(json.dumps(report, indent=2), flush=True)
    if check_only:
        return
    s = dict(frozen["summary"])
    s.update(
        station_identities=len(stations),
        absorbed_source_records=len(removed),
        confirmed_multi_source_groups=sum(
            int(r["absorbed_source_count"]) > 0 for r in stations
        ),
        review_source_pairs=len(remaining),
        review_station_identities=len(all_review),
        identity_review_station_identities=len(pending_ids),
        review_groups=len(clusters),
        stations_without_identity_review=len(stations) - len(pending_ids),
        stations_needing_location_review=len(locations),
        stations_without_identity_or_location_review=len(stations) - len(all_review),
        location_only_review_stations=len(locations - pending_ids),
        country_counts=dict(Counter(r["country"] for r in stations)),
        manual_review_applied=True,
        manual_review_summary=report,
    )
    tables = dict(
        duplicates_removed=removed,
        duplicate_candidates_for_review=remaining,
        review_groups=clusters,
        review_stations=[r for r in stations if r["candidate_id"] in all_review],
        duplicate_pair_evidence=list(pairs.values()),
        station_counts_by_country=counts,
        cr2_dga_source_preference_audit=engine.preference_audit(stations, {}),
    )
    save_verified_csv(base / "CAMELS-SPAT-SA-stations.csv", stations)
    for name, data in tables.items():
        save_verified_csv(cat / (name + ".csv"), data)
    audit = base / "audit"
    audit.mkdir(exist_ok=True)
    save_verified_csv(audit / "manual_review_pair_decisions.csv", outcomes)
    save_verified_csv(audit / "manual_review_main_source_choices.csv", changes)
    save_verified_csv(
        audit / "station_identity_crosswalk_after_manual_review.csv",
        [
            dict(
                previous_candidate_id=gid,
                candidate_id=ids[
                    json.loads(r["confirmed_source_station_keys_json"])[0]
                ],
                source_keys_json=r["confirmed_source_station_keys_json"],
            )
            for gid, r in baseline.items()
        ],
    )
    (audit / "manual_review_application_summary.json").write_text(
        json.dumps(report, indent=2)
    )
    (cat / "support/summary.json").write_text(json.dumps(s, indent=2))
    val = dict(frozen["validation"])
    val.update(
        station_identities=len(stations),
        absorbed_source_records=len(removed),
        manual_review_application=report,
        main_ranking_scope="Automatic measured-date ranking, overridden by explicit reviewed source choices",
    )
    (cat / "support/validation.json").write_text(json.dumps(val, indent=2))
    paths = sorted(list(cat.glob("*.csv")) + list((cat / "support").glob("*.json")))
    (cat / "SHA256SUMS.txt").write_text(
        "".join(sha(p) + "  " + str(p.relative_to(cat)) + "\n" for p in paths)
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("dataset", choices=["daily", "subdaily"])
    ap.add_argument("--choices", type=Path)
    ap.add_argument("--refresh-baseline", action="store_true")
    ap.add_argument("--check-only", action="store_true")
    a = ap.parse_args()
    main(a.dataset, a.choices, a.refresh_baseline, a.check_only)
