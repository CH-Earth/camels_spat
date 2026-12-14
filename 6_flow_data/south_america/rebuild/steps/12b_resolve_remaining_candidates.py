#!/usr/bin/env python3
"""Resolve the frozen remaining candidates independently for daily or subdaily without splitting confirmed gauges.

Only the dataset-specific pending review pairs nominate additional unions. Existing confirmed
identities are atomic. Shared official-ID anchors can resolve river-label-only
or missing value-corroboration issues across those existing groups, provided all
member coordinates are <=20 km and no other metadata/ID conflicts occur. Without
an official anchor, a river-only exception requires exact normalized station
names, <=10 km and adequately supported KGE >=0.99. Ambiguous competing local IDs
are never assigned by edge order. Main-source preference applies only to the
dataset-specific original review scope: local agencies before CAMELS/GRDC; rank local sources by measured dates, with no Hidroweb override.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from config import PACKAGE, SUPPORT, WORK, PROJECT_ROOT, RAW_ROOT

from pathlib import Path
from collections import Counter
from itertools import combinations
import argparse, csv, gzip, hashlib, json, os, sys

PROJECT = PROJECT_ROOT
V2 = WORK
sys.path.insert(0, str(PACKAGE / "src"))
DATASET = (
    sys.argv[1]
    if len(sys.argv) > 1 and sys.argv[1] in {"daily", "subdaily"}
    else "daily"
)
BASE = V2 / "stations" / DATASET
CAT = BASE / "work/station_catalogue"
FROZEN = V2 / "inputs/review_automation" / DATASET / "baseline.json.gz"
os.environ["CAMELS_RELEASE_DIR"] = str(BASE)
os.environ["CAMELS_DATA_ROOT"] = str(RAW_ROOT)
sys.path.insert(0, str(PACKAGE / "src/station_pipeline"))
import deduplicate_filtered_stations as engine
from identify_station_duplicates import Groups, official_tokens, distance, similar_name
from resolve_same_provider_local import protected
from table_io import save_verified_csv

csv.field_size_limit(50000000)
VERSION = "independent_timestep_official_anchor_river_exception_local_first_v2"
RIVER = "Contradictory specific river labels"


def read(p):
    with p.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1048576), b""):
            h.update(b)
    return h.hexdigest()


def jt(x):
    return json.dumps(x, ensure_ascii=False, separators=(",", ":"), allow_nan=False)


def typed_pair(r):
    p = dict(r)
    for k, v in p.items():
        if v in {"True", "False"}:
            p[k] = v == "True"
        elif k.startswith(
            ("kge_", "overlap_", "distance_", "alternative_distance_")
        ) or k in {
            "name_similarity",
            "reported_area_relative_difference_pct",
            "comparable_area_relative_difference_pct",
        }:
            if v == "" and k in {"kge_2009_min", "distance_km"}:
                p[k] = None
            elif v:
                try:
                    p[k] = float(v)
                except ValueError:
                    pass
    return p


def freeze_baseline(refresh=False):
    if FROZEN.exists() and not refresh:
        return
    source = (
        BASE / "work/filtered_station_tables/stations_filtered_before_duplicates.csv"
    )
    catalogue = BASE / "CAMELS-SPAT-SA-stations.csv"
    stations = read(catalogue)
    reviews = read(BASE / "work/station_catalogue/duplicate_candidates_for_review.csv")
    evidence = read(BASE / "work/station_catalogue/duplicate_pair_evidence.csv")
    ids = {p[side + "_candidate_id"] for p in reviews for side in ["left", "right"]}
    groups = [
        dict(
            candidate_id=r["candidate_id"],
            sources=json.loads(r["confirmed_source_station_keys_json"]),
            main=r["main_source_station_key"],
            local_resolution_id=r.get("local_provider_resolution_id", ""),
            manual={k: r.get(k, "") for k in engine.MANUAL},
        )
        for r in stations
    ]
    pair_sha = sha(BASE / "work/station_catalogue/duplicate_candidates_for_review.csv")
    prior_fp = hashlib.sha256(
        (DATASET + pair_sha + sha(catalogue) + "national_local_only_v1").encode()
    ).hexdigest()
    data = dict(
        schema="independent_review_baseline_v2",
        dataset_option=DATASET,
        before_station_count=len(stations),
        before_review_pair_count=len(reviews),
        station_sha256=sha(catalogue),
        review_sha256=pair_sha,
        filtered_sha256=sha(source),
        previous_review_fingerprint=prior_fp,
        groups=groups,
        review_scope_original_groups=sorted(ids),
        review_source_pairs=[json.loads(p["source_pair_key"]) for p in reviews],
        pair_evidence=evidence,
    )
    FROZEN.parent.mkdir(parents=True, exist_ok=True)
    FROZEN.write_bytes(gzip.compress(jt(data).encode(), mtime=0))


def main(plan_only=False):
    frozen = json.loads(gzip.decompress(FROZEN.read_bytes()))
    source_file = (
        BASE / "work/filtered_station_tables/stations_filtered_before_duplicates.csv"
    )
    assert (
        sha(source_file) == frozen["filtered_sha256"]
    ), "Refresh the scoped baseline if eligibility inputs change"
    rows0 = read(source_file)
    rows = {r["source_station_key"]: r for r in rows0}
    print(
        "Rebuilding identity context for",
        len(rows),
        "unchanged eligible sources",
        flush=True,
    )
    context, _, _ = engine.identity_context(rows0)
    pairs = {
        tuple(
            sorted([r["left_source_station_key"], r["right_source_station_key"]])
        ): typed_pair(r)
        for r in frozen["pair_evidence"]
    }
    original = {tuple(sorted(g["sources"])): g for g in frozen["groups"]}
    original_by_source = {k: g for g in frozen["groups"] for k in g["sources"]}
    assert set(original_by_source) == set(rows)
    scope_ids = set(frozen["review_scope_original_groups"])
    scope = {k for k, g in original_by_source.items() if g["candidate_id"] in scope_ids}
    proposals = [tuple(sorted(p)) for p in frozen["review_source_pairs"]]
    engine.POLICY = dict(engine.DEFAULT_POLICY)
    groups = Groups(rows)
    for g in frozen["groups"]:
        for k in g["sources"][1:]:
            groups.link(g["sources"][0], k)
    original_qualified = {k: bool(p["pair_auto_qualified"]) for k, p in pairs.items()}
    proofs = {}
    blockers = []
    union_audit = []

    def pair(a, b):
        k = tuple(sorted([a, b]))
        if k not in pairs:
            p = engine.pair_metadata(*k, rows, context)
            p.update(
                kge_status="Unavailable: no previous assessed comparison for this additional member pair",
                kge_adequate_overlap=False,
                kge_2009_min=None,
                overlap_days=0,
                overlap_observations=0,
                pair_auto_qualified=False,
                metadata_pair_auto_qualified=False,
                kge_standalone_qualified=False,
            )
            pairs[k] = p
        return pairs[k]

    def direct_qualification(a, b):
        k = tuple(sorted([a, b]))
        p = pair(a, b)
        if (
            original_by_source[a]["candidate_id"]
            == original_by_source[b]["candidate_id"]
        ):
            return original_qualified.get(k, False)
        if not {a, b} <= scope or protected({a, b}, rows, context):
            return False
        blocks = set(json.loads(p["blocking_reasons_json"]))
        if blocks - {RIVER}:
            return False
        d = p["distance_km"]
        if d is None:
            return False
        shared = set(context[a]["tokens"]) & set(context[b]["tokens"])
        if shared and d <= 20:
            return True
        adequate = p.get("kge_status") == "Calculated" and engine.truth(
            p.get("kge_adequate_overlap")
        )
        kge = p.get("kge_2009_min")
        if blocks == {RIVER}:
            return (
                d <= 10
                and adequate
                and kge is not None
                and kge >= 0.99
                and bool(similar_name(rows[a]["station_name"]))
                and similar_name(rows[a]["station_name"])
                == similar_name(rows[b]["station_name"])
            )
        return bool(
            p.get("metadata_pair_auto_qualified") or p.get("kge_standalone_qualified")
        ) and d <= (20 if shared else 10)

    def register(a, b, route, anchor=None):
        k = tuple(sorted([a, b]))
        p = pair(a, b)
        old = json.loads(p["blocking_reasons_json"])
        proof = dict(
            route=route,
            official_anchor=list(anchor) if anchor else None,
            original_blocking_reasons=old,
            left_original_group=original_by_source[a]["candidate_id"],
            right_original_group=original_by_source[b]["candidate_id"],
        )
        proofs[k] = proof
        p["original_blocking_reasons_before_review_automation_json"] = jt(old)
        p["river_label_disagreement_preserved"] = RIVER in old
        p["blocking_reasons_json"] = jt([x for x in old if x != RIVER])
        p["review_automation_proof_json"] = jt(proof)
        p["pair_auto_qualified"] = True
        p["metadata_pair_auto_qualified"] = bool(anchor)
        p["strong_kge_source_assignment_conflict"] = False
        routes = json.loads(p["matching_routes_json"])
        p["matching_routes_json"] = jt(sorted(set(routes + [route])))
        p["basis"] += (
            "; Scoped remaining-review automation: "
            + route
            + "; original river labels retained"
        )

    def component_candidates(phase):
        graph = Groups(groups.members)
        edges = []
        for a, b in proposals:
            ga, gb = groups.find(a), groups.find(b)
            if ga == gb or not direct_qualification(a, b):
                continue
            p = pair(a, b)
            if str(p.get("review_decision", "")).strip().casefold() in {
                "keep separate",
                "keep_separate",
            }:
                continue
            shared = context[a]["tokens"] & context[b]["tokens"]
            if phase == "official" and not shared:
                continue
            if protected(groups.members[ga] | groups.members[gb], rows, context):
                blockers.append(
                    dict(
                        phase=phase,
                        source_pair=sorted([a, b]),
                        reason="Protected provider or official IDs",
                        members=sorted(groups.members[ga] | groups.members[gb]),
                    )
                )
                continue
            graph.link(ga, gb)
            edges.append((a, b))
        return [roots for roots in graph.members.values() if len(roots) > 1], edges

    for phase in ["official", "name_value"]:
        components, edges = component_candidates(phase)
        for roots in sorted(components, key=lambda x: sorted(x)):
            members = set().union(*(groups.members[r] for r in roots))
            if protected(members, rows, context):
                blockers.append(
                    dict(
                        phase=phase,
                        reason="Competing assignments would join different provider/official IDs; no edge-order choice made",
                        members=sorted(members),
                    )
                )
                continue
            common = None
            for root in roots:
                tokens = set().union(
                    *(context[k]["tokens"] for k in groups.members[root])
                )
                common = tokens if common is None else common & tokens
            # A shared provider-local token alone is not an official cross-provider anchor.
            common = sorted(t for t in common or set() if "|PROVIDER_" not in t[0])
            anchor = common[0] if phase == "official" and common else None
            failures = []
            cross = [
                (a, b)
                for a, b in combinations(sorted(members), 2)
                if groups.find(a) != groups.find(b)
            ]
            for a, b in cross:
                p = pair(a, b)
                blocks = set(json.loads(p["blocking_reasons_json"]))
                if anchor:
                    # Every existing confirmed group must contain the actual common official ID.
                    # All independent member coordinates and all hard metadata conflicts are checked.
                    okay = (
                        not (blocks - {RIVER})
                        and p["distance_km"] is not None
                        and p["distance_km"] <= 20
                    )
                else:
                    okay = direct_qualification(a, b)
                if not okay:
                    failures.append([a, b])
            if failures:
                blockers.append(
                    dict(
                        phase=phase,
                        reason="Whole-group member checks not satisfied",
                        members=sorted(members),
                        blocking_pairs=failures,
                    )
                )
                for a, b in edges:
                    if a in members and b in members:
                        pairs[tuple(sorted([a, b]))]["group_merge_blocked"] = True
                        pairs[tuple(sorted([a, b]))]["group_blocking_pairs_json"] = jt(
                            failures
                        )
                continue
            route = (
                "confirmed_group_shared_official_id_within_20km"
                if anchor
                else "river_only_name_within_10km_kge_ge_099_or_existing_complete_evidence"
            )
            for a, b in cross:
                register(a, b, route, anchor)
            oldids = sorted({original_by_source[k]["candidate_id"] for k in members})
            union_audit.append(
                dict(
                    phase=phase,
                    route=route,
                    official_anchor_json=jt(anchor),
                    original_candidate_ids_json=jt(oldids),
                    source_keys_json=jt(sorted(members)),
                    identity_reduction=len(roots) - 1,
                )
            )
            first = min(members)
            for k in sorted(members):
                groups.link(first, k)
    print(
        "Additional identity reductions:",
        sum(x["identity_reduction"] for x in union_audit),
        flush=True,
    )
    # Whole-group protection is independently asserted after every proposed union phase.
    for members in groups.members.values():
        assert not protected(members, rows, context)
        for a, b in combinations(sorted(members), 2):
            if (
                original_by_source[a]["candidate_id"]
                != original_by_source[b]["candidate_id"]
            ):
                assert tuple(sorted([a, b])) in proofs

    policy_preferred = engine.preferred_main

    def choose(records):
        keys = {r["source_station_key"] for r in records}
        if keys & scope:
            local = [r for r in records if r["dataset_group"] == "local_datasets"]
            return policy_preferred(local or records)
        old = original.get(tuple(sorted(keys)))
        if old and old["main"] in keys:
            return rows[old["main"]]
        return policy_preferred(records)

    engine.preferred_main = choose
    # Retain old resolver provenance for unchanged groups. New groups carry all prior
    # group metadata in explicit audit columns instead of a misleading single ID.
    forced = {
        k: (g["main"], g["local_resolution_id"])
        for k, g in original.items()
        if g["local_resolution_id"]
        and k in {tuple(sorted(m)) for m in groups.members.values()}
        and not set(k) & scope
    }
    stations, removed, ids, mains, snapshots = engine.make_catalogue(
        rows, context, groups, pairs, forced
    )
    priority_changes = []
    new_group_keys = {tuple(sorted(m)) for m in groups.members.values()}
    for r in stations:
        keys = json.loads(r["confirmed_source_station_keys_json"])
        previous = [original_by_source[k] for k in keys]
        previous = {g["candidate_id"]: g for g in previous}
        if set(keys) & scope:
            assert (
                r["main_source_station_key"]
                == choose([rows[k] for k in keys])["source_station_key"]
            )
            r["remaining_duplicate_local_main_required"] = any(
                rows[k]["dataset_group"] == "local_datasets" for k in keys
            )
            r["main_source_selection"] = (
                "Remaining-review representative: national/local agencies before CAMELS/GRDC; valid measured dates rank local sources; no mandatory Hidroweb priority; manual source choices remain free"
            )
            r["review_automation_policy"] = VERSION
            r["prior_station_groups_metadata_json"] = jt(list(previous.values()))
            r["review_automation_new_identity_merge"] = len(previous) > 1
            r["automatic_river_label_exceptions_json"] = jt(
                [
                    dict(source_pair=list(k), **proofs[k])
                    for k in proofs
                    if set(k) <= set(keys)
                ]
            )
            if len(previous) > 1 or any(
                g["main"] != r["main_source_station_key"] for g in previous.values()
            ):
                priority_changes.append(
                    dict(
                        candidate_id=r["candidate_id"],
                        station_name=r["station_name"],
                        previous_candidate_ids_json=jt(sorted(previous)),
                        previous_mains_json=jt(
                            {k: v["main"] for k, v in previous.items()}
                        ),
                        main_source=r["main_source"],
                        main_source_station_key=r["main_source_station_key"],
                        identity_groups_combined=len(previous),
                        priority_rule=r["main_source_selection"],
                    )
                )
    # Recompute whole-group blockers after accepted joins so the HTML does not
    # display an obsolete blocker that was resolved by the new official-ID rule.
    current_members = {
        r["candidate_id"]: set(json.loads(r["confirmed_source_station_keys_json"]))
        for r in stations
    }
    for p in pairs.values():
        p["group_merge_blocked"] = False
        p["group_blocking_pairs_json"] = "[]"
    for a, b in proposals:
        if ids[a] == ids[b] or protected(
            current_members[ids[a]] | current_members[ids[b]], rows, context
        ):
            continue
        p = pair(a, b)
        if direct_qualification(a, b):
            fail = [
                sorted([x, y])
                for x in current_members[ids[a]]
                for y in current_members[ids[b]]
                if not direct_qualification(x, y)
            ]
            if fail:
                p["group_merge_blocked"] = True
                p["group_blocking_pairs_json"] = jt(sorted(fail))
    reviews = engine.apply_review(pairs, ids, rows, snapshots, mains, context)
    # Review nominations remain scoped to original comparisons and explicit whole-group
    # blockers. No unrelated station pair is introduced by this incremental operation.
    original_review = set(proposals)
    original_review.update(
        tuple(sorted(k))
        for p in frozen["pair_evidence"]
        if p.get("review_required") == "True"
        for k in json.loads(p.get("group_blocking_pairs_json") or "[]")
    )
    reviews = [
        p
        for p in reviews
        if tuple(sorted([p["left_source_station_key"], p["right_source_station_key"]]))
        in original_review
    ]
    # Keep every original unresolved, legally mergeable candidate visible even
    # if its former group-block flag changed; do not reduce the count by hiding it.
    visible = {
        tuple(sorted([p["left_source_station_key"], p["right_source_station_key"]]))
        for p in reviews
    }
    for a, b in proposals:
        if (
            ids[a] == ids[b]
            or (a, b) in visible
            or protected(
                current_members[ids[a]] | current_members[ids[b]], rows, context
            )
        ):
            continue
        p = pair(a, b)
        p.update(
            review_required=True,
            review_priority="High",
            review_category="Unresolved scoped candidate",
            review_decision="Pending",
        )
        for side, k in [("left", a), ("right", b)]:
            p[side + "_metadata_json"] = jt(snapshots[k])
        reviews.append(p)
    clusters = engine.review_groups(stations, reviews)
    byid = {r["candidate_id"]: r for r in stations}
    outcomes = []
    for a, b in proposals:
        p = pairs[a, b]
        same = ids[a] == ids[b]
        status = (
            "Automatically consolidated"
            if same
            else (
                "Kept separate: protected IDs/provider"
                if protected(
                    set(json.loads(byid[ids[a]]["confirmed_source_station_keys_json"]))
                    | set(
                        json.loads(byid[ids[b]]["confirmed_source_station_keys_json"])
                    ),
                    rows,
                    context,
                )
                else "Still requires review"
            )
        )
        outcomes.append(
            dict(
                source_pair_key=jt([a, b]),
                left_source_station_key=a,
                right_source_station_key=b,
                left_candidate_id=ids[a],
                right_candidate_id=ids[b],
                outcome=status,
                main_source=byid[ids[a]]["main_source"] if same else "",
                main_source_station_key=mains[ids[a]] if same else "",
                automatic_proof_json=jt(proofs.get((a, b), {})),
            )
        )
    assert sum(x["outcome"] == "Still requires review" for x in outcomes) == len(
        reviews
    )
    # Conservation, metadata/header integrity, priority and no unsafe transitive unions.
    assert len(stations) + len(removed) == len(rows)
    seen = set()
    for r in stations:
        members = set(json.loads(r["confirmed_source_station_keys_json"]))
        main = r["main_source_station_key"]
        assert main in members and not seen & members
        seen |= members
        assert not protected(members, rows, context)
        assert json.loads(r["main_metadata_json"]) == engine.snapshot(
            rows[main], context
        )
        assert {
            x["source_station_key"]
            for x in json.loads(r["absorbed_station_metadata_json"])
        } == members - {main}
        for m in json.loads(r["absorbed_station_metadata_json"]):
            assert m == engine.snapshot(rows[m["source_station_key"]], context)
        assert int(r["valid_measurement_days"]) == int(
            rows[main]["valid_measurement_days"]
        )
        assert (
            json.loads(r["main_timeseries_header_json"])["source_station_key"] == main
        )
        assert len(json.loads(r["all_source_products_json"])) == sum(
            len(json.loads(rows[k]["series_definitions_json"])) for k in members
        )
        for a, b in combinations(sorted(members), 2):
            if (
                original_by_source[a]["candidate_id"]
                == original_by_source[b]["candidate_id"]
            ):
                continue
            proof = proofs[a, b]
            fresh = engine.pair_metadata(a, b, rows, context)
            assert not set(json.loads(fresh["blocking_reasons_json"])) - {RIVER}
            if proof["official_anchor"]:
                token = tuple(proof["official_anchor"])
                for k in [a, b]:
                    assert any(
                        token in context[x]["tokens"]
                        for x in original_by_source[k]["sources"]
                    )
                assert fresh["distance_km"] <= 20
            else:
                assert direct_qualification(a, b)
    assert seen == set(rows)
    assert sum(int(r["product_record_count"]) for r in stations) == sum(
        len(json.loads(r["series_definitions_json"])) for r in rows.values()
    )
    gid_lookup = {g["candidate_id"]: ids[g["sources"][0]] for g in frozen["groups"]}
    assert all(
        all(ids[k] == gid_lookup[g["candidate_id"]] for k in g["sources"])
        for g in frozen["groups"]
    )
    review_ids = {p[s + "_candidate_id"] for p in reviews for s in ["left", "right"]}
    all_review_ids = review_ids | {
        r["candidate_id"] for r in stations if r["location_review_required"]
    }
    summary = json.loads((CAT / "support/summary.json").read_text())
    summary.pop("mixed_is_union_of_separately_qualified_sources", None)
    summary.update(
        method=VERSION,
        station_identities=len(stations),
        absorbed_source_records=len(removed),
        confirmed_multi_source_groups=sum(
            int(r["absorbed_source_count"]) > 0 for r in stations
        ),
        review_source_pairs=len(reviews),
        review_station_identities=len(all_review_ids),
        identity_review_station_identities=len(review_ids),
        review_groups=len(clusters),
        stations_without_identity_review=len(stations) - len(review_ids),
        stations_needing_location_review=sum(
            r["location_review_required"] for r in stations
        ),
        stations_without_identity_or_location_review=len(stations)
        - len(all_review_ids),
        location_only_review_stations=len(all_review_ids - review_ids),
        all_proposed_source_pairs=len(pairs),
        country_counts=dict(Counter(r["country"] for r in stations)),
        scoped_review_automation=True,
        review_automation_policy=VERSION,
        review_automation_before_pairs=frozen["before_review_pair_count"],
        review_automation_before_stations=frozen["before_station_count"],
    )
    report = dict(
        passed=True,
        policy=VERSION,
        before_stations=frozen["before_station_count"],
        after_stations=len(stations),
        additional_station_identity_consolidations=frozen["before_station_count"]
        - len(stations),
        before_review_pairs=frozen["before_review_pair_count"],
        after_review_pairs=len(reviews),
        outcomes=dict(Counter(x["outcome"] for x in outcomes)),
        scoped_original_groups=len(scope_ids),
        source_priority_changes=len(priority_changes),
        no_existing_confirmed_identity_split=True,
        different_ids_same_provider_or_official_system_never_merged=True,
        every_new_group_member_pair_checked=True,
        all_source_metadata_and_products_preserved=True,
        eligibility_unchanged=True,
        discharge_values_unchanged=True,
        dataset_option=DATASET,
        availability_and_deduplication_independent=True,
        previous_review_fingerprint=frozen["previous_review_fingerprint"],
    )
    audit = BASE / "audit"
    audit.mkdir(exist_ok=True)
    save_verified_csv(audit / "automatic_review_pair_outcomes.csv", outcomes)
    save_verified_csv(audit / "automatic_review_group_merges.csv", union_audit)
    save_verified_csv(
        audit / "automatic_review_main_source_changes.csv", priority_changes
    )
    save_verified_csv(
        audit / "automatic_river_label_identity_exceptions.csv",
        [
            dict(left_source_station_key=a, right_source_station_key=b, **proof)
            for (a, b), proof in sorted(proofs.items())
        ],
    )
    (CAT / "support/review_automation_blocked_components.json").write_text(
        json.dumps(blockers, indent=2)
    )
    (audit / "automatic_review_resolution_summary.json").write_text(
        json.dumps(report, indent=2)
    )
    print(json.dumps(report, indent=2), flush=True)
    if plan_only:
        return
    for r in removed:
        p = pairs[tuple(json.loads(r["direct_main_pair_key"]))]
        for k in [
            "kge_status",
            "kge_2009_min",
            "kge_adequate_overlap",
            "overlap_days",
            "kge_review_band",
        ]:
            r[k] = p.get(k, "")
        r["kge_used_for_removal"] = (
            False
            if p.get("review_automation_proof_json")
            else p.get("kge_used_for_merging", False)
        )
        r["review_automation_proof_json"] = p.get("review_automation_proof_json", "")
        if p.get("review_automation_proof_json"):
            r["removal_reason"] = (
                "Confirmed remaining-review identity under official-ID/strict agreement rules; local representative ranked within this timestep; all metadata and products preserved"
            )
    counts = [
        dict(
            country=c,
            input_source_records=sum(r["country"] == c for r in rows0),
            deduplicated_station_entries=sum(r["country"] == c for r in stations),
            absorbed_source_records=sum(r["country"] == c for r in removed),
            stations_with_identity_review=sum(
                r["country"] == c and r["identity_review_required"] for r in stations
            ),
            stations_with_location_review=sum(
                r["country"] == c and r["location_review_required"] for r in stations
            ),
            stations_in_review_table=sum(
                r["country"] == c and r["candidate_id"] in all_review_ids
                for r in stations
            ),
            source_coordinate_filter_applied_before_matching=True,
        )
        for c in sorted({r["country"] for r in rows0})
    ]
    tables = {
        "duplicates_removed": removed,
        "duplicate_candidates_for_review": reviews,
        "review_groups": clusters,
        "review_stations": [r for r in stations if r["candidate_id"] in all_review_ids],
        "duplicate_pair_evidence": [
            {
                k: v
                for k, v in p.items()
                if k not in {"left_metadata_json", "right_metadata_json"}
            }
            for p in pairs.values()
        ],
        "station_counts_by_country": counts,
    }
    save_verified_csv(BASE / "CAMELS-SPAT-SA-stations.csv", stations)
    for name, data in tables.items():
        save_verified_csv(CAT / (name + ".csv"), data)
    save_verified_csv(
        audit / "station_identity_crosswalk_after_review_automation.csv",
        [
            dict(
                previous_candidate_id=g["candidate_id"],
                candidate_id=gid_lookup[g["candidate_id"]],
                source_keys_json=jt(g["sources"]),
            )
            for g in frozen["groups"]
        ],
    )
    (CAT / "support/summary.json").write_text(json.dumps(summary, indent=2))
    validation = json.loads((CAT / "support/validation.json").read_text())
    validation.update(report)
    validation.update(
        station_identities=len(stations),
        absorbed_source_records=len(removed),
        main_ranking_uses_valid_distinct_days=True,
        main_ranking_scope="Local source representatives ranked by measured dates within this timestep; no Hidroweb override",
    )
    (CAT / "support/validation.json").write_text(json.dumps(validation, indent=2))
    (CAT / "support/review_automation_inputs.json").write_text(
        json.dumps(
            dict(
                baseline=str(FROZEN.relative_to(V2)),
                baseline_sha256=sha(FROZEN),
                script_sha256=sha(Path(__file__)),
                filtered_sha256=sha(source_file),
                policy=VERSION,
            ),
            indent=2,
        )
    )
    paths = [p for p in CAT.glob("*.csv")] + list((CAT / "support").glob("*.json"))
    (CAT / "SHA256SUMS.txt").write_text(
        "".join(sha(p) + "  " + str(p.relative_to(CAT)) + "\n" for p in sorted(paths))
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", choices=["daily", "subdaily"])
    parser.add_argument("--refresh-baseline", action="store_true")
    parser.add_argument("--plan-only", action="store_true")
    args = parser.parse_args()
    freeze_baseline(args.refresh_baseline)
    main(args.plan_only)
