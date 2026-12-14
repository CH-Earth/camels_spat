"""Conservative, pairwise-consistent identity consolidation after source selection."""

from config import PACKAGE, SUPPORT, WORK, PROJECT_ROOT, RAW_ROOT


from workflow_paths import relative_to_root
from table_io import save_verified_csv
from source_product_scope import allowed_ons_product
from final_station_rules import (
    preferred_main,
    valid as valid_source_coordinates,
    preference_audit,
)
from pathlib import Path
from collections import Counter, defaultdict
from itertools import combinations
import argparse, csv, hashlib, json, os, re

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from workflow_paths import ROOT, BASE, RAW, FILTERED, DEDUP
from identify_station_duplicates import (
    read,
    xy,
    distance,
    name_score,
    similar_name,
    exact_name,
    official_tokens,
    find_matches,
    Groups,
)
from remove_confirmed_duplicates import winner_key
from rebuild_candidate_catalogue import source_metadata, area_values, statistic, kind
from duplicate_review_triage import distance_evidence

csv.field_size_limit(50000000)
VERSION = "official_id_20km_name_coordinate_kge097_or_strong_kge099_v10"
DEFAULT_POLICY = dict(
    version=VERSION,
    availability_precedes_duplicates=True,
    cross_source_duplicates_only=True,
    source_identity_field="source",
    one_record_per_source_per_identity=True,
    same_source_pairs_excluded_from_duplicate_review=True,
    shared_source_groups_never_merge=True,
    shared_id_max_distance_km=20,
    exact_name_max_distance_km=10,
    exact_coordinate_name_similarity=0.9,
    name_normalization="Unicode NFKD and casefold; remove combining accents; replace punctuation with spaces; collapse whitespace; require exact equality after normalization",
    name_matches_require_independent_corroboration=True,
    area_agreement_relative_difference=0.1,
    reported_area_conflict_relative_difference=0.25,
    missing_area_does_not_block_shared_id=True,
    exact_coordinates_are_not_rounded=True,
    name_only_max_review_distance_km=100,
    kge_possible_threshold=0.95,
    kge_strong_threshold=0.99,
    kge_never_merges_or_selects_main=False,
    kge_never_selects_main=True,
    kge_auto_accept_threshold=0.99,
    unavailable_kge_retained_for_review=True,
    conflicting_official_ids_always_separate=True,
    kge_standalone_identity_route=True,
    name_coordinate_kge_threshold=0.97,
    name_coordinate_kge_operator=">=",
    kge_possible_operator=">=",
    all_group_member_pairs_must_qualify=True,
    metadata_groups_require_complete_pair_qualification=True,
    ons_ana_identifier_parsing="Split F_numeric at underscore and compare normalized numeric section in BR_ANA namespace",
    remaining_duplicate_main_sources_local_only=True,
    ranking="Valid distinct measured days descending; latest valid date; provider station key; CR2/DGA exact-period tie rule",
)
POLICY = dict(DEFAULT_POLICY)
FINAL = "CAMELS-SPAT-SA-stations"
MANUAL = [
    "review_decision",
    "review_selected_source_key",
    "review_latitude",
    "review_longitude",
    "review_drainage_area_km2",
    "review_notes",
    "reviewed_by",
    "reviewed_date",
    "spatial_review_status",
]
BAD_NAMES = {
    "",
    "unknown",
    "unnamed",
    "sin nombre",
    "sem nome",
    "no informado",
    "na",
    "n a",
    "s n",
    "0",
    "rio",
    "river",
    "estacao",
    "estacion",
}


def jt(value):
    return json.dumps(value, ensure_ascii=False, separators=(",", ":"), allow_nan=False)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def truth(value):
    return value is True or value == "True"


def key(row):
    return row["source_station_key"]


def provider(row):
    return str(row["source"]).strip().casefold()


def river_name(value):
    text = similar_name(value)
    text = re.sub(
        "^(?:(?:rio|river|ribeirao|ribeira|arroyo|quebrada|corrego|r)[ ]+)+", "", text
    )
    text = " ".join(
        (
            w
            for w in text.split()
            if w not in {"de", "do", "da", "dos", "das", "del", "la", "el", "the"}
        )
    )
    return "" if text in BAD_NAMES else text


def identity_context(rows):
    ina = {
        r["station_id"]: r
        for r in read(ROOT / "INA/inventory/all_stations_inventory.csv")
    }
    snih = {
        r["station_id"]: r
        for r in read(ROOT / "SNIH/inventory/all_stations_inventory.csv")
    }
    meta = source_metadata(rows)
    context = {}
    for row in rows:
        tokens = {(ns, v) for (ns, v, _) in official_tokens(row, ina, snih)}
        values = area_values(row, meta)
        relocations = []
        for record in meta.get(row["station_id"], []):
            for field, value in record["metadata"].items():
                field_norm = similar_name(field)
                text = str(value)
                if (
                    re.search("relocat|relocal|traslad|desloc|moved", field_norm)
                    and text.strip().casefold()
                    not in {"", "false", "0", "no", "none", "nan"}
                    or (
                        field_norm
                        in {
                            "comment",
                            "comments",
                            "remark",
                            "remarks",
                            "note",
                            "notes",
                            "observacao",
                            "observaciones",
                            "description",
                        }
                        and re.search(
                            "\\brelocated\\b|\\bstation moved\\b|estaci[oó]n trasladada|esta[cç][aã]o (?:transferida|deslocada)",
                            text,
                            re.I,
                        )
                    )
                ):
                    relocations.append(
                        dict(
                            path=record["inventory_file"], field=field, text=text[:600]
                        )
                    )
        outlets = [
            dict(
                latitude=record["metadata"]["outlet_camels_lat"],
                longitude=record["metadata"]["outlet_camels_lon"],
                area_km2=record["metadata"].get("area_km2", ""),
                path=record["metadata"].get(
                    "attributes_file", record["inventory_file"]
                ),
                basis="Published CAMELS-CL delineated outlet; not the independent primary gauge coordinate",
            )
            for record in meta.get(row["station_id"], [])
            if record["metadata"].get("outlet_camels_lat")
            and record["metadata"].get("outlet_camels_lon")
        ]
        context[key(row)] = dict(
            tokens=tokens,
            areas=values,
            river=river_name(row["river"]),
            relocation=relocations,
            inventory_metadata=meta.get(row["station_id"], []),
            published_outlets=outlets,
        )
    return (context, ina, snih)


def pair_metadata(left, right, rows, context):
    (left, right) = sorted([left, right])
    (a, b) = (rows[left], rows[right])
    (ca, cb) = (context[left], context[right])
    d = distance(a, b)
    shared = sorted(ca["tokens"] & cb["tokens"])
    shared_namespaces = {ns for (ns, _) in shared}
    by_a = defaultdict(set)
    by_b = defaultdict(set)
    for ns, value in ca["tokens"]:
        by_a[ns].add(value)
    for ns, value in cb["tokens"]:
        by_b[ns].add(value)
    conflicts = [
        dict(namespace=ns, left=sorted(by_a[ns]), right=sorted(by_b[ns]))
        for ns in sorted(set(by_a) & set(by_b))
        if not by_a[ns] & by_b[ns]
    ]
    (ra, rb) = (ca["river"], cb["river"])
    river_same = bool(ra and rb and (ra == rb))
    river_partial = bool(
        ra
        and rb
        and (set(ra.split()) <= set(rb.split()) or set(rb.split()) <= set(ra.split()))
    )
    river_conflict = bool(ra and rb and (not river_same) and (not river_partial))
    unknown = (
        lambda c: not c
        or c.casefold().startswith("unknown")
        or c in {"NO INFORMADO", "Unknown"}
    )
    country_conflict = (
        not unknown(a["country"])
        and (not unknown(b["country"]))
        and (a["country"] != b["country"])
    )
    known = lambda c: [v["value"] for v in c["areas"] if v["unit"] == "km2"]
    reported = lambda c: [
        v["value"] for v in c["areas"] if v["unit"] == "km2" and v["kind"] == "reported"
    ]
    (va, vb) = (known(ca), known(cb))
    (pa, pb) = (reported(ca), reported(cb))
    rel = lambda x, y: abs(x - y) / max(x, y)
    dif = min((rel(x, y) for x in pa or va for y in pb or vb), default=None)
    reported_dif = min((rel(x, y) for x in pa for y in pb), default=None)
    internal_area_conflict = any(
        (
            len(v) > 1
            and (max(v) - min(v)) / max(v)
            > POLICY["reported_area_conflict_relative_difference"]
            for v in [pa, pb]
        )
    )
    area_conflict = internal_area_conflict or (
        reported_dif is not None
        and reported_dif > POLICY["reported_area_conflict_relative_difference"]
    )
    area_same = (
        dif is not None
        and dif <= POLICY["area_agreement_relative_difference"]
        and (not area_conflict)
    )
    coordinate_conflict = truth(a["metadata_coordinate_conflict"]) or truth(
        b["metadata_coordinate_conflict"]
    )
    relocation = bool(ca["relocation"] or cb["relocation"])
    name_exact = bool(
        exact_name(a["station_name"])
        and exact_name(a["station_name"]) == exact_name(b["station_name"])
    )
    name_normalized = bool(
        similar_name(a["station_name"])
        and similar_name(a["station_name"]) == similar_name(b["station_name"])
    )
    meaningful = (
        similar_name(a["station_name"]) not in BAD_NAMES
        and similar_name(b["station_name"]) not in BAD_NAMES
    )
    coords_exact = xy(a) is not None and xy(a) == xy(b)
    score = name_score(a["station_name"], b["station_name"])
    routes = []
    if shared and d is not None and (d <= POLICY["shared_id_max_distance_km"]):
        routes.append("shared_identifier_within_20km")
    if (
        meaningful
        and name_normalized
        and (d is not None)
        and (d <= POLICY["exact_name_max_distance_km"])
    ):
        routes.append("normalized_name_within_10km")
    if (
        meaningful
        and coords_exact
        and (score >= POLICY["exact_coordinate_name_similarity"])
    ):
        routes.append("exact_coordinates_similar_name")
    same_source = provider(a) == provider(b)
    blocking = (
        ["Same source: distinct station entries are never duplicates"]
        if same_source
        else []
    )
    from peru_station_identity import keep_separate_pairs

    human_separate = tuple(sorted((left, right))) in keep_separate_pairs(BASE.name)
    if human_separate:
        blocking.append("Explicit human keep-separate decision")
    for flag, label in [
        (bool(conflicts), "Conflicting identifiers in the same coding namespace"),
        (river_conflict, "Contradictory specific river labels"),
        (country_conflict, "Contradictory reported countries"),
        (coordinate_conflict, "Conflicting original inventory coordinates"),
        (relocation, "Documented relocation evidence"),
        (
            area_conflict,
            "Reported area disagreement exceeds 25% or source areas conflict",
        ),
    ]:
        if flag:
            blocking.append(label)
    support = []
    if river_same:
        support.append("Same normalized specific river name")
    if area_same:
        support.append("Comparable published km2 areas agree within 10%")
    accepted = (
        bool(routes) and (not blocking) and ("shared_identifier_within_20km" in routes)
    )
    reasons = []
    if shared and (d is None or d > POLICY["shared_id_max_distance_km"]):
        reasons.append(
            "Shared identifier without independently valid coordinates within 20 km"
        )
    reasons.extend(blocking)
    if routes and "shared_identifier_within_20km" not in routes and (not support):
        reasons.append(
            "Name/location match lacks independent river or area corroboration"
        )
    if not routes and (not reasons):
        reasons.append("Metadata do not establish a confirmed match")
    return dict(
        left_source_station_key=left,
        right_source_station_key=right,
        **distance_evidence(a, b),
        same_source=same_source,
        left_source_identity=provider(a),
        right_source_identity=provider(b),
        shared_identifiers_json=jt(shared),
        identifier_conflicts_json=jt(conflicts),
        name_similarity=score,
        exact_name=name_exact,
        normalized_name_match=name_normalized,
        exact_coordinates=coords_exact,
        river_match=river_same,
        river_compatible_partial_label=river_partial,
        river_conflict=river_conflict,
        country_conflict=country_conflict,
        coordinate_metadata_conflict=coordinate_conflict,
        documented_relocation=relocation,
        relocation_evidence_json=jt(ca["relocation"] + cb["relocation"]),
        comparable_area_relative_difference_pct=100 * dif if dif is not None else "",
        reported_area_relative_difference_pct=(
            100 * reported_dif if reported_dif is not None else ""
        ),
        area_corroboration=area_same,
        reported_area_conflict=area_conflict,
        left_area_values_json=jt(ca["areas"]),
        right_area_values_json=jt(cb["areas"]),
        matching_routes_json=jt(routes),
        corroboration_json=jt(support),
        blocking_reasons_json=jt(blocking),
        pair_auto_qualified=accepted,
        basis="; ".join(routes + support + reasons),
        group_merge_blocked=False,
        group_blocking_pairs_json="[]",
        review_decision="Pending",
        review_notes="",
    )


def qualify_pair(p):
    """Accept metadata routes with KGE corroboration, or protected strong KGE."""
    routes = [
        r for r in json.loads(p["matching_routes_json"]) if r != "strong_kge_ge_099"
    ]
    shared = "shared_identifier_within_20km" in routes
    v = p.get("kge_2009_min")
    adequate = (
        p.get("kge_status") == "Calculated"
        and truth(p.get("kge_adequate_overlap", False))
        and (v not in (None, ""))
    )
    corroborating = adequate and float(v) >= POLICY["name_coordinate_kge_threshold"]
    metadata = (
        bool(routes)
        and (not json.loads(p["blocking_reasons_json"]))
        and (shared or (bool(json.loads(p["corroboration_json"])) and corroborating))
    )
    protected = (
        p["same_source"]
        or bool(json.loads(p["identifier_conflicts_json"]))
        or "Explicit human keep-separate decision"
        in json.loads(p["blocking_reasons_json"])
    )
    strong = (
        adequate and float(v) >= POLICY["kge_auto_accept_threshold"] and (not protected)
    )
    if strong:
        routes.append("strong_kge_ge_099")
    p.update(
        pair_auto_qualified=metadata or strong,
        metadata_pair_auto_qualified=metadata,
        matching_routes_json=jt(routes),
        identity_requires_kge=bool(routes) and (not shared),
        kge_identity_requirement_met=corroborating,
        kge_standalone_identity_route=True,
        kge_standalone_qualified=strong,
        kge_used_for_merging=False,
        kge_accepted_path_json="[]",
    )
    suffix = "Name/location route requires adequate KGE >=0.97"
    if routes and (not shared) and (not corroborating) and (suffix not in p["basis"]):
        p["basis"] += "; " + suffix
    if strong and "KGE >=0.99 confirms identity" not in p["basis"]:
        p[
            "basis"
        ] += (
            "; KGE >=0.99 confirms identity; provider and official-ID protections apply"
        )
    return p


def add_comparisons(pairs, rows):
    # Metadata-only review resolution reuses assessed evidence without loading NetCDF.
    from compare_duplicate_discharge import compare

    tasks = [
        dict(left=a, right=b) for ((a, b), p) in pairs.items() if "kge_status" not in p
    ]
    if tasks:
        for result in compare(tasks, rows, max_cached_series=24):
            p = pairs[
                result["left_source_station_key"], result["right_source_station_key"]
            ]
            p.update(
                {
                    k: v
                    for (k, v) in result.items()
                    if k not in {"left_source_station_key", "right_source_station_key"}
                }
            )
    for p in pairs.values():
        qualify_pair(p)


def build_pairs(rows, context, ina, snih):
    (edges, other) = find_matches(rows, ina, snih)
    keys = {tuple(sorted([r["left"], r["right"]])) for r in edges + other}
    normalized = defaultdict(list)
    for k, row in rows.items():
        n = similar_name(row["station_name"])
        if n and n not in BAD_NAMES:
            normalized[n].append(k)
    for items in normalized.values():
        for a, b in combinations(sorted(items), 2):
            d = distance(rows[a], rows[b])
            if d is not None and d <= POLICY["exact_name_max_distance_km"]:
                keys.add((a, b))
    return {pair: pair_metadata(*pair, rows, context) for pair in sorted(keys)}


def group_sources(rows, context, pairs, metadata_only=False):
    groups = Groups(rows)
    accepted = []
    blocked = []
    qualifies = lambda p: (
        p["metadata_pair_auto_qualified"] if metadata_only else p["pair_auto_qualified"]
    )
    proposals = [r for r in pairs.values() if qualifies(r)]
    proposals.sort(
        key=lambda r: (
            not bool(json.loads(r["shared_identifiers_json"])),
            r["distance_km"],
            -len(json.loads(r["corroboration_json"])),
            r["left_source_station_key"],
            r["right_source_station_key"],
        )
    )
    for p in proposals:
        (a, b) = (p["left_source_station_key"], p["right_source_station_key"])
        (ga, gb) = (groups.find(a), groups.find(b))
        if ga == gb:
            continue
        fail = []
        for x in sorted(groups.members[ga]):
            for y in sorted(groups.members[gb]):
                pair = tuple(sorted([x, y]))
                if pair not in pairs:
                    pairs[pair] = pair_metadata(*pair, rows, context)
                    add_comparisons({pair: pairs[pair]}, rows)
                if not qualifies(pairs[pair]):
                    fail.append(pair)
        if fail:
            p["group_merge_blocked"] = True
            p["group_blocking_pairs_json"] = jt(fail)
            blocked.append(p)
            for pair in fail:
                pairs[pair]["group_merge_blocked"] = True
                pairs[pair]["group_blocking_pairs_json"] = jt([[a, b]])
            continue
        groups.link(ga, gb)
        accepted.append((a, b))
    membership = {
        key: root for (root, members) in groups.members.items() for key in members
    }
    for members in groups.members.values():
        assert len({provider(rows[k]) for k in members}) == len(
            members
        ), "A group cannot contain two entries from the same source"
        for a, b in combinations(sorted(members), 2):
            assert qualifies(pairs[a, b])
    return (groups, membership, accepted, blocked)


def protect_ambiguous_kge_assignments(rows, context, pairs):
    """Withhold ambiguous strong components instead of assigning by edge order."""
    (metadata, membership, _, _) = group_sources(
        rows, context, pairs, metadata_only=True
    )
    links = [
        (a, b)
        for ((a, b), p) in pairs.items()
        if p["kge_standalone_qualified"] and membership[a] != membership[b]
    ]
    components = Groups(metadata.members)
    for a, b in links:
        components.link(membership[a], membership[b])
    conflicts = []
    for roots in components.members.values():
        if len(roots) < 2:
            continue
        members = set().union(*(metadata.members[r] for r in roots))
        duplicate_provider = len({provider(rows[k]) for k in members}) != len(members)
        official_conflict = False
        for a, b in combinations(sorted(members), 2):
            (ta, tb) = (context[a]["tokens"], context[b]["tokens"])
            for ns in {n for (n, _) in ta} & {n for (n, _) in tb}:
                if not {v for (n, v) in ta if n == ns} & {
                    v for (n, v) in tb if n == ns
                }:
                    official_conflict = True
        if not duplicate_provider and (not official_conflict):
            continue
        conflicts.append(sorted(members))
        for a, b in links:
            if a in members and b in members:
                p = pairs[a, b]
                p.update(
                    strong_kge_source_assignment_conflict=True,
                    pair_auto_qualified=p["metadata_pair_auto_qualified"],
                )
    return conflicts


def get_manual():
    archive = BASE / "inputs/station_manual_reviews.json"
    manual = json.loads(archive.read_text()) if archive.is_file() else {}
    for path in [BASE / (FINAL + ".csv"), DEDUP / "review_stations.csv"]:
        if not path.is_file():
            continue
        for row in read(path):
            saved = manual.get(row["candidate_id"], {}).get("manual_fields", {})
            for field in MANUAL:
                value = row.get(field, "")
                if value and (field, value) not in {
                    ("review_decision", "Pending"),
                    ("spatial_review_status", "Not reviewed"),
                }:
                    saved[field] = value
            manual[row["candidate_id"]] = dict(
                manual_fields=saved,
                source_record_keys_json=row.get("source_record_keys_json", ""),
            )
    return manual


def snapshot(row, context):
    return dict(
        row,
        area_values=context[key(row)]["areas"],
        series_definitions=json.loads(row["series_definitions_json"]),
        source_quality_counts=json.loads(row["source_quality_counts_json"]),
        relocation_evidence=context[key(row)]["relocation"],
        original_inventory_metadata=context[key(row)]["inventory_metadata"],
        published_catchment_outlets=context[key(row)]["published_outlets"],
    )


def make_catalogue(
    rows, context, groups, pairs, resolved_mains=None, review_local_groups=None
):
    manual = get_manual()
    stations = []
    removed = []
    id_by_source = {}
    main_by_id = {}
    snapshots = {k: snapshot(r, context) for (k, r) in rows.items()}
    for members in sorted(groups.members.values(), key=lambda v: sorted(v)):
        keys = sorted(members)
        gid = "station_" + hashlib.sha256(jt(keys).encode()).hexdigest()[:16]
        records = sorted([rows[k] for k in keys], key=winner_key)
        best = records[0]
        saved = manual.get(gid, {}).get("manual_fields", {})
        requested = saved.get("review_selected_source_key", "")
        assert (
            not requested or requested in members
        ), "Manual main source is outside the confirmed group"
        forced = (resolved_mains or {}).get(tuple(keys))
        main = (
            rows[forced[0]]
            if forced
            else rows[requested] if requested else preferred_main(records)
        )
        mk = key(main)
        main_by_id[gid] = mk
        local_records = [r for r in records if r["dataset_group"] == "local_datasets"]
        review_local = gid in (review_local_groups or set()) and bool(local_records)
        if review_local and main["dataset_group"] != "local_datasets":
            main = preferred_main(local_records)
            mk = key(main)
            main_by_id[gid] = mk
        if (
            review_local
            and requested
            and (rows[requested]["dataset_group"] != "local_datasets")
        ):
            requested = ""
        for k in keys:
            id_by_source[k] = gid
        aliases = [k for k in keys if k != mk]
        ordered = [main] + [r for r in records if key(r) != mk]
        row = dict(
            main,
            candidate_id=gid,
            confirmed_station_group_id=gid,
            duplicates_evaluated=True,
            physical_station_duplicates_removed=bool(aliases),
            duplicate_matching_method=VERSION,
            main_source=main["source"],
            main_source_station_key=mk,
            main_station_code=main["station_code"],
            local_provider_resolution_id=forced[1] if forced else "",
            main_source_selection=(
                "User rule: original local provider with nonshorter measured record"
                if forced
                else (
                    "Manual source choice preserved"
                    if requested
                    else DEFAULT_POLICY["ranking"]
                )
            ),
            remaining_duplicate_local_main_required=review_local,
            main_source_valid_measurement_days=int(main["valid_measurement_days"]),
            main_source_first_valid_observation=main["first_valid_observation"],
            main_source_last_valid_observation=main["last_valid_observation"],
            coverage_representative_source_key=key(best),
            coverage_representative_valid_measurement_days=int(
                best["valid_measurement_days"]
            ),
            source_record_count=len(keys),
            source_record_keys_json=jt(keys),
            confirmed_source_station_keys_json=jt(keys),
            available_sources="; ".join(sorted({r["source"] for r in records})),
            absorbed_source_count=len(aliases),
            absorbed_sources="; ".join(sorted({rows[k]["source"] for k in aliases})),
            absorbed_station_ids="; ".join(aliases),
            absorbed_source_station_keys_json=jt(aliases),
            absorbed_station_names="; ".join(
                (
                    rows[k]["source"]
                    + " "
                    + rows[k]["station_code"]
                    + ": "
                    + rows[k]["station_name"]
                    for k in aliases
                )
            ),
            absorbed_station_metadata_json=jt([snapshots[k] for k in aliases]),
            main_metadata_json=jt(snapshots[mk]),
            confirmed_duplicate_review_required=False,
            all_group_pairs_checked=True,
            station_operational_status=(
                "Operational"
                if any((truth(r["valid_data_in_2026"]) for r in records))
                else "Unknown"
            ),
            any_source_valid_data_in_2026=any(
                (truth(r["valid_data_in_2026"]) for r in records)
            ),
            any_source_valid_data_from_1980=any(
                (truth(r["valid_data_from_1980"]) for r in records)
            ),
            station_first_valid_observation=min(
                (r["first_valid_observation"] for r in records)
            ),
            station_last_valid_observation=max(
                (r["last_valid_observation"] for r in records)
            ),
            station_availability_basis="Every linked source passed availability before matching; no dates or values pooled across sources",
            source_selection_rules_json=jt(
                {key(r): r["selection_rule"] for r in records}
            ),
            review_decision=saved.get("review_decision") or "Pending",
            review_selected_source_key=requested,
            spatial_review_status=saved.get("spatial_review_status") or "Not reviewed",
            river_network_checked=False,
            catchment_delineated=False,
        )
        if review_local:
            row["main_source_selection"] = (
                "User rule for remaining duplicate cases: national/local source is main irrespective of CAMELS/GRDC coverage; rank local sources by measured dates and existing tie-breaks"
            )
        for field in MANUAL:
            if field not in row:
                row[field] = saved.get(field, "")
        for field in ["station_name", "country", "river"]:
            donor = next((r for r in ordered if str(r[field]).strip()), None)
            row[field] = donor[field] if donor else ""
            row[
                ("name" if field == "station_name" else field) + "_source_station_key"
            ] = (key(donor) if donor else "")
        loc = next((r for r in ordered if xy(r) is not None), None)
        row.update(
            latitude=loc["latitude"] if loc else "",
            longitude=loc["longitude"] if loc else "",
            coordinate_source_station_key=key(loc) if loc else "",
        )
        av = [v for r in ordered for v in context[key(r)]["areas"]]
        reported = [v for v in av if v["unit"] == "km2" and v["kind"] == "reported"]
        refs = [v for v in av if v["unit"] == "km2"]
        area = next(
            (v for v in reported or refs if v["source_station_key"] == mk),
            next(iter(reported or refs), None),
        )
        row.update(
            drainage_area_km2=area["value"] if area else "",
            drainage_area_reference_type=area["kind"] if area else "",
            drainage_area_source_station_key=area["source_station_key"] if area else "",
            drainage_area_source_field=area["field"] if area else "",
            drainage_area_source_path=area["path"] if area else "",
            area_candidates_json=jt(av),
            all_reported_area_values="; ".join(
                (
                    f"{v['source_station_key']} [{v['field']}]={v['value']} km2"
                    for v in reported
                )
            ),
            existing_delineated_area_values="; ".join(
                (
                    f"{v['source_station_key']} [{v['field']}]={v['value']} km2"
                    for v in refs
                    if v["kind"] == "existing_delineation"
                )
            ),
            area_missing_confirmed_km2=not bool(area),
        )
        inside = [pairs[tuple(sorted([a, b]))] for (a, b) in combinations(keys, 2)]
        spread = max(
            (p["distance_km"] for p in inside if p["distance_km"] is not None),
            default=0 if loc else "",
        )
        row.update(
            coordinate_spread_km=spread,
            coordinate_conflict=any(
                (truth(r["metadata_coordinate_conflict"]) for r in records)
            ),
            coordinate_candidates_json=jt(
                [
                    dict(
                        source_station_key=key(r),
                        latitude=r["latitude"],
                        longitude=r["longitude"],
                        coordinate_variants=json.loads(r["coordinate_variants_json"]),
                        published_catchment_outlets=context[key(r)][
                            "published_outlets"
                        ],
                    )
                    for r in ordered
                ]
            ),
            published_outlet_references_json=jt(
                [
                    dict(source_station_key=key(r), **outlet)
                    for r in ordered
                    for outlet in context[key(r)]["published_outlets"]
                ]
            ),
            published_outlet_reference_available=any(
                (context[key(r)]["published_outlets"] for r in ordered)
            ),
            area_review_required=not bool(area)
            or any((p["reported_area_conflict"] for p in inside)),
            confirmed_match_rules_json=jt(
                sorted(
                    {
                        route
                        for p in inside
                        for route in json.loads(p["matching_routes_json"])
                    }
                )
            ),
        )
        jobs = [
            dict(source_station_key=key(r), source=r["source"], definition=j)
            for r in ordered
            for j in json.loads(r["series_definitions_json"])
        ]
        row.update(
            all_source_products_json=jt(jobs),
            product_record_count=len(jobs),
            available_source_grains="; ".join(
                sorted({j["definition"]["grain"] for j in jobs})
            ),
            discharge_statistics="; ".join(
                sorted({statistic(j["definition"]) for j in jobs})
            ),
            discharge_product_kinds="; ".join(
                sorted(
                    {kind(rows[j["source_station_key"]], j["definition"]) for j in jobs}
                )
            ),
            source_paths_json=jt(sorted({j["definition"]["path"] for j in jobs})),
        )
        row["main_timeseries_header_json"] = jt(
            dict(
                candidate_id=gid,
                source_station_key=mk,
                source=main["source"],
                station_code=main["station_code"],
                station_name=row["station_name"],
                country=row["country"],
                river=row["river"],
                latitude=row["latitude"],
                longitude=row["longitude"],
                drainage_area_km2=row["drainage_area_km2"],
                name_source_station_key=row["name_source_station_key"],
                country_source_station_key=row["country_source_station_key"],
                river_source_station_key=row["river_source_station_key"],
                coordinate_source_station_key=row["coordinate_source_station_key"],
                drainage_area_source_station_key=row[
                    "drainage_area_source_station_key"
                ],
                series_definitions=json.loads(main["series_definitions_json"]),
                observations_modified=False,
                source_clock_preserved=True,
            )
        )
        for field in [
            "station_code",
            "latitude",
            "longitude",
            "drainage_area_km2",
            "inventory_status",
            "first_valid_observation",
            "last_valid_observation",
            "valid_measurement_days",
        ]:
            row["absorbed_" + field + "_by_source"] = "; ".join(
                (k + "=" + str(rows[k][field]) for k in aliases)
            )
        stations.append(row)
        for alias in aliases:
            p = pairs[tuple(sorted([mk, alias]))]
            assert p["pair_auto_qualified"]
            removed.append(
                dict(
                    rows[alias],
                    candidate_id=gid,
                    duplicates_evaluated=True,
                    physical_station_duplicates_removed=True,
                    input_duplicates_evaluated=rows[alias]["duplicates_evaluated"],
                    input_physical_station_duplicates_removed=rows[alias][
                        "physical_station_duplicates_removed"
                    ],
                    retained_source_station_key=mk,
                    retained_source=main["source"],
                    retained_station_code=main["station_code"],
                    retained_station_name=main["station_name"],
                    retained_valid_measurement_days=int(main["valid_measurement_days"]),
                    removed_valid_measurement_days=int(
                        rows[alias]["valid_measurement_days"]
                    ),
                    valid_measured_day_difference=int(main["valid_measurement_days"])
                    - int(rows[alias]["valid_measurement_days"]),
                    removal_reason=(
                        "User-approved original-provider local-record resolution; all metadata/products retained"
                        if p.get("local_provider_resolution")
                        else (
                            "User-accepted strong KGE identity link/path; original metadata/products retained"
                            if p.get("kge_used_for_merging")
                            else "Confirmed metadata duplicate; all original metadata/products retained"
                        )
                    ),
                    direct_main_match_rules_json=p["matching_routes_json"],
                    direct_main_corroboration_json=p["corroboration_json"],
                    distance_to_main_km=p["distance_km"],
                    direct_main_pair_key=jt(sorted([mk, alias])),
                    removed_as_duplicate=True,
                    source_metadata_json=jt(snapshots[alias]),
                )
            )
    return (stations, removed, id_by_source, main_by_id, snapshots)


def apply_review(pairs, id_by_source, rows, snapshots, main_by_id, context):
    oldpath = DEDUP / "duplicate_candidates_for_review.csv"
    old = {r["source_pair_key"]: r for r in read(oldpath)} if oldpath.is_file() else {}
    group_providers = defaultdict(set)
    for source_key, gid in id_by_source.items():
        group_providers[gid].add(provider(rows[source_key]))
    group_tokens = defaultdict(lambda: defaultdict(set))
    for source_key, gid in id_by_source.items():
        for ns, value in context[source_key]["tokens"]:
            group_tokens[gid][ns].add(value)
    for pair, p in sorted(pairs.items()):
        (a, b) = pair
        p["source_pair_key"] = jt(pair)
        (ga, gb) = (id_by_source[a], id_by_source[b])
        p.update(
            left_candidate_id=ga,
            right_candidate_id=gb,
            left_main_source_key=main_by_id[ga],
            right_main_source_key=main_by_id[gb],
            confirmed_same_group=ga == gb,
            kge_used_for_merging=p.get("kge_used_for_merging", False),
        )
        shared = bool(json.loads(p["shared_identifiers_json"]))
        d = p["distance_km"]
        distant = (
            not shared
            and d is not None
            and (d > POLICY["name_only_max_review_distance_km"])
        )
        score = p.get("kge_2009_min")
        adequate = p.get("kge_adequate_overlap", False)
        conflict = (
            bool(json.loads(p["blocking_reasons_json"]))
            or p["group_merge_blocked"]
            or shared
        )
        supported = score is not None and adequate
        possible = not distant and (
            not supported or score >= POLICY["kge_possible_threshold"]
        )
        overlap = sorted(group_providers[ga] & group_providers[gb]) if ga != gb else []
        id_conflicts = (
            [
                ns
                for ns in set(group_tokens[ga]) & set(group_tokens[gb])
                if not group_tokens[ga][ns] & group_tokens[gb][ns]
            ]
            if ga != gb
            else []
        )
        source_allowed = not p["same_source"] and (not overlap) and (not id_conflicts)
        review = (
            ga != gb and source_allowed and (not distant) and (possible or conflict)
        )
        band = (
            "Unavailable KGE"
            if score is None
            else (
                "Insufficient overlap/variation"
                if not adequate
                else (
                    "Confirmed KGE >=0.99; group constraints require review"
                    if score >= 0.99
                    else (
                        "Possible duplicate: KGE >=0.95"
                        if score >= 0.95
                        else "KGE <0.95"
                    )
                )
            )
        )
        decision = (
            "Confirmed automatic duplicate"
            if ga == gb
            else (
                "Different official IDs: kept separate"
                if id_conflicts
                else (
                    "Same source: kept separate"
                    if p["same_source"]
                    else (
                        "Groups share a source: kept separate"
                        if overlap
                        else (
                            "Strong KGE confirmed; protected source assignment requires review"
                            if review and p.get("strong_kge_source_assignment_conflict")
                            else (
                                "Name-only pair farther than 100 km"
                                if distant
                                else (
                                    "Group consistency conflict"
                                    if p["group_merge_blocked"]
                                    else (
                                        "Metadata conflict requires review"
                                        if review and conflict
                                        else (
                                            band
                                            if review
                                            else "Keep separate in the evidence screen"
                                        )
                                    )
                                )
                            )
                        )
                    )
                )
            )
        )
        p.update(
            possible_duplicate=possible and ga != gb and source_allowed,
            shared_group_sources_json=jt(overlap),
            source_rule_eligible_for_review=source_allowed,
            metadata_review_required=review and conflict,
            review_required=review,
            group_identifier_conflict_namespaces_json=jt(id_conflicts),
            identifier_rule_eligible_for_review=not bool(id_conflicts),
            review_category=decision,
            kge_review_band=band,
            review_priority=(
                "High"
                if review and (conflict or (supported and score >= 0.99) or d is None)
                else "Medium" if review else "None"
            ),
            review_decision=old.get(p["source_pair_key"], {}).get(
                "review_decision", "Pending"
            ),
            review_notes=old.get(p["source_pair_key"], {}).get("review_notes", ""),
        )
        for prefix, k in [("left", a), ("right", b)]:
            r = rows[k]
            for field in [
                "source",
                "station_code",
                "national_station_code",
                "station_name",
                "country",
                "river",
                "latitude",
                "longitude",
                "drainage_area_km2",
                "inventory_status",
                "valid_measurement_days",
                "first_valid_observation",
                "last_valid_observation",
                "operational_status",
            ]:
                p[prefix + "_" + field] = r[field]
            if review:
                p[prefix + "_metadata_json"] = jt(snapshots[k])
    return [p for p in pairs.values() if p["review_required"]]


def review_groups(stations, pairs):
    byid = {r["candidate_id"]: r for r in stations}
    group = Groups(byid)
    active = set()
    by_station = defaultdict(list)
    active.update(
        (
            r["candidate_id"]
            for r in stations
            if xy(r) is None or r["coordinate_conflict"]
        )
    )
    for p in pairs:
        (a, b) = (p["left_candidate_id"], p["right_candidate_id"])
        group.link(a, b)
        active.update([a, b])
        by_station[a].append(p)
        by_station[b].append(p)
    clusters = []
    cluster_by_station = {}
    for members in group.members.values():
        if not members & active:
            continue
        ids = sorted(members)
        gid = "review_" + hashlib.sha256(jt(ids).encode()).hexdigest()[:12]
        evidence = [
            p
            for p in pairs
            if p["left_candidate_id"] in members and p["right_candidate_id"] in members
        ]
        priority = (
            "High"
            if not evidence or any((p["review_priority"] == "High" for p in evidence))
            else "Medium"
        )
        clusters.append(
            dict(
                review_cluster_id=gid,
                review_priority=priority,
                station_count=len(ids),
                source_record_count=sum((byid[k]["source_record_count"] for k in ids)),
                review_type=(
                    "Identity and associated location" if evidence else "Location only"
                ),
                candidate_ids_json=jt(ids),
                pair_count=len(evidence),
                countries="; ".join(sorted({byid[k]["country"] for k in ids})),
                station_names="; ".join((byid[k]["station_name"] for k in ids)),
                review_decision="Pending",
                review_notes="",
            )
        )
        for k in ids:
            cluster_by_station[k] = gid
    for row in stations:
        evidence = by_station[row["candidate_id"]]
        partners = {
            (
                p["right_candidate_id"]
                if p["left_candidate_id"] == row["candidate_id"]
                else p["left_candidate_id"]
            )
            for p in evidence
        }
        row.update(
            review_cluster_id=cluster_by_station.get(row["candidate_id"], ""),
            candidate_partner_count=len(partners),
            candidate_partner_ids_json=jt(sorted(partners)),
            identity_review_required=bool(evidence),
            identity_review_priority=(
                "High"
                if any((p["review_priority"] == "High" for p in evidence))
                else "Medium" if evidence else "None"
            ),
            identity_review_reasons="; ".join(
                sorted({p["review_category"] for p in evidence})
            ),
            max_review_kge=max(
                (
                    p["kge_2009_min"]
                    for p in evidence
                    if p.get("kge_2009_min") is not None
                ),
                default="",
            ),
            location_review_required=xy(row) is None or row["coordinate_conflict"],
            spatial_review_status=row["spatial_review_status"],
        )
        row["review_type"] = (
            "Identity and location"
            if evidence and row["location_review_required"]
            else (
                "Identity only"
                if evidence
                else "Location only" if row["location_review_required"] else "None"
            )
        )
        row["review_priority"] = (
            "High"
            if row["location_review_required"]
            or row["identity_review_priority"] == "High"
            else row["identity_review_priority"]
        )
    for p in pairs:
        p["review_cluster_id"] = cluster_by_station[p["left_candidate_id"]]
    return sorted(
        clusters, key=lambda r: (r["review_priority"], r["review_cluster_id"])
    )


def load_inputs():
    path = FILTERED / "stations_filtered_before_duplicates.csv"
    published = {
        name: digest
        for (digest, name) in (
            v.split("  ", 1)
            for v in (FILTERED / "SHA256SUMS.txt").read_text().splitlines()
        )
    }
    assert sha(path) == published[path.name]
    summary = json.loads((FILTERED / "support/summary.json").read_text())
    manifest = json.loads((FILTERED / "support/input_manifest.json").read_text())
    active = json.loads((BASE / "inputs/station_availability_policy.json").read_text())
    assert active == summary["policy"] == manifest["policy"]
    assert active["selection_stage"] == "source_records_before_duplicates"
    rows = read(path)
    assert len(rows) == summary["retained_source_entries"]
    assert all(
        (
            r["selection_result"] == "Keep"
            and r["duplicates_evaluated"] == "False"
            and (int(r["valid_measurement_days"]) > 0)
            for r in rows
        )
    )
    assert len({key(r) for r in rows}) == len(rows)
    assert all(
        (
            all(
                (
                    allowed_ons_product(j)
                    for j in json.loads(r["series_definitions_json"])
                )
            )
            for r in rows
            if r["source"] == "ONS"
        )
    ), "ONS operational/component products are outside scope"
    for inp in manifest["inputs"]:
        assert sha(ROOT / inp["path"]) == inp["sha256"]
    for item in manifest["source_files"]:
        st = (ROOT / item["path"]).stat()
        if (st.st_size, st.st_mtime_ns) != (item["bytes"], item["mtime_ns"]):
            assert (
                st.st_size == item["bytes"]
                and abs(st.st_mtime_ns - item["mtime_ns"]) <= 128
            ), "Refresh source assessments before matching"
            item["assessed_mtime_ns_before_precision_reconciliation"] = item["mtime_ns"]
            item["mtime_ns"] = st.st_mtime_ns
    metadata_paths = [
        ROOT / "INA/inventory/all_stations_inventory.csv",
        ROOT / "SNIH/inventory/all_stations_inventory.csv",
        ROOT / "CAMELS_REFERENCE/inventory/camels_updated_station_inventory.csv",
        RAW / "support/original_inventory_metadata.jsonl.gz",
    ]
    manifest["metadata_inputs_current"] = [
        dict(path=str(relative_to_root(p)), sha256=sha(p)) for p in metadata_paths
    ]
    return (rows, summary, manifest)


def validate(stations, removed, rows, groups, pairs, id_by_source, context):
    assert len(stations) + len(removed) == len(rows)
    assert len({r["candidate_id"] for r in stations}) == len(stations)
    seen = set()
    mainkeys = set()
    for row in stations:
        members = json.loads(row["source_record_keys_json"])
        assert len({provider(rows[k]) for k in members}) == len(members)
        main = row["main_source_station_key"]
        mainkeys.add(main)
        assert not seen & set(members)
        seen.update(members)
        assert id_by_source[main] == row["candidate_id"]
        pool = (
            [rows[k] for k in members if rows[k]["dataset_group"] == "local_datasets"]
            if row.get("remaining_duplicate_local_main_required")
            else [rows[k] for k in members]
        )
        if not row["review_selected_source_key"] and (
            not row.get("local_provider_resolution_id")
        ):
            assert main == key(preferred_main(pool))
        assert row["main_source_valid_measurement_days"] == int(
            rows[main]["valid_measurement_days"]
        )
        assert json.loads(row["main_metadata_json"]) == snapshot(rows[main], context)
        aliases = json.loads(row["absorbed_station_metadata_json"])
        assert {key(r) for r in aliases} == set(members) - {main}
        for r in aliases:
            assert r == snapshot(rows[key(r)], context)
        header = json.loads(row["main_timeseries_header_json"])
        assert header["series_definitions"] == json.loads(
            rows[main]["series_definitions_json"]
        )
        products = json.loads(row["all_source_products_json"])
        assert len(products) == sum(
            (len(json.loads(rows[k]["series_definitions_json"])) for k in members)
        )
        for a, b in combinations(sorted(members), 2):
            independently = pair_metadata(a, b, rows, context)
            independently.update(
                {
                    k: pairs[a, b].get(k)
                    for k in ["kge_status", "kge_adequate_overlap", "kge_2009_min"]
                }
            )
            qualify_pair(independently)
            if pairs[a, b].get("local_provider_resolution"):
                assert (
                    row["local_provider_resolution_id"]
                    == pairs[a, b]["local_provider_resolution_id"]
                )
                continue
            if pairs[a, b].get("kge_used_for_merging"):
                assert json.loads(pairs[a, b]["kge_accepted_path_json"])
                continue
            assert independently["pair_auto_qualified"]
            limit = (
                POLICY["shared_id_max_distance_km"]
                if json.loads(independently["shared_identifiers_json"])
                else POLICY["exact_name_max_distance_km"]
            )
            assert (
                independently["distance_km"] is not None
                and independently["distance_km"] <= limit
            )
        assert row["station_operational_status"] == (
            "Operational"
            if any((truth(rows[k]["valid_data_in_2026"]) for k in members))
            else "Unknown"
        )
    assert seen == set(rows) and mainkeys.isdisjoint({key(r) for r in removed})
    assert mainkeys | {key(r) for r in removed} == set(rows)
    for r in removed:
        assert all(
            (
                r[k] == v
                for (k, v) in rows[key(r)].items()
                if k
                not in {"duplicates_evaluated", "physical_station_duplicates_removed"}
            )
        )
        assert r["input_duplicates_evaluated"] == rows[key(r)]["duplicates_evaluated"]
        assert (
            r["input_physical_station_duplicates_removed"]
            == rows[key(r)]["physical_station_duplicates_removed"]
        )
        assert r["retained_source_station_key"] in mainkeys
    return dict(
        passed=True,
        input_source_records=len(rows),
        station_identities=len(stations),
        absorbed_source_records=len(removed),
        every_original_source_accounted_for_once=True,
        main_ranking_uses_valid_distinct_days=True,
        all_automatic_group_pairs_independently_rechecked=True,
        no_same_source_records_merged=True,
        same_source_and_overlapping_provider_groups_not_reviewed_as_duplicates=True,
        all_main_and_absorbed_metadata_exactly_preserved=True,
        all_original_product_definitions_preserved=True,
        availability_not_reapplied_or_pooled=True,
        user_accepted_kge_identity_paths_checked=True,
        original_observation_files_unchanged=True,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inspect", action="store_true")
    args = parser.parse_args()
    global POLICY
    config = BASE / "inputs/station_duplicate_policy.json"
    POLICY = (
        json.loads(config.read_text()) if config.is_file() else dict(DEFAULT_POLICY)
    )
    assert (
        POLICY["version"] == VERSION
        and POLICY["cross_source_duplicates_only"]
        and POLICY["one_record_per_source_per_identity"]
    )
    DEDUP.mkdir(exist_ok=True)
    support = DEDUP / "support"
    support.mkdir(exist_ok=True)
    (rows0, availability, input_manifest) = load_inputs()
    rows = {key(r): r for r in rows0}
    (context, ina, snih) = identity_context(rows0)
    pairs = build_pairs(rows, context, ina, snih)
    print(
        f"Calculating/reusing KGE for {len(pairs)} proposed pairs before route qualification.",
        flush=True,
    )
    add_comparisons(pairs, rows)
    protected_components = protect_ambiguous_kge_assignments(rows, context, pairs)
    (groups, membership, accepted, blocked) = group_sources(rows, context, pairs)
    print(
        jt(
            dict(
                input_source_records=len(rows),
                metadata_pairs=len(pairs),
                auto_qualified_pairs=sum(
                    (p["pair_auto_qualified"] for p in pairs.values())
                ),
                automatic_groups=sum((len(v) > 1 for v in groups.members.values())),
                station_identities=len(groups.members),
                absorbed_records=len(rows) - len(groups.members),
                group_merges_blocked=len(blocked),
                metadata_blocking_reasons=dict(
                    Counter(
                        (
                            reason
                            for p in pairs.values()
                            for reason in json.loads(p["blocking_reasons_json"])
                        )
                    )
                ),
            )
        ),
        flush=True,
    )
    if args.inspect:
        return
    config.write_text(json.dumps(POLICY, indent=2))
    previous_mains = (
        {
            r["candidate_id"]: r["main_source_station_key"]
            for r in read(BASE / (FINAL + ".csv"))
        }
        if (BASE / (FINAL + ".csv")).is_file()
        else {}
    )
    from resolve_same_provider_local import apply as resolve_local

    (resolved_mains, local_audit) = resolve_local(
        rows, context, groups, pairs, pair_metadata, add_comparisons
    )
    membership = {
        k: root for (root, members) in groups.members.items() for k in members
    }
    for (a, b), p in pairs.items():
        used = (
            membership[a] == membership[b]
            and (not p["metadata_pair_auto_qualified"])
            and p["kge_standalone_qualified"]
        )
        p.update(
            kge_used_for_merging=used,
            kge_accepted_path_json=jt([a, b]) if used else "[]",
        )
    kge_acceptance = dict(
        accepted_strong_kge_links=sum(
            (p["kge_used_for_merging"] for p in pairs.values())
        ),
        strong_kge_components_with_source_conflicts=len(protected_components),
        protected_conflicting_components=protected_components,
        standalone_kge_route_disabled=False,
        every_member_pair_must_qualify=True,
    )
    (stations, removed, id_by_source, main_by_id, snapshots) = make_catalogue(
        rows, context, groups, pairs, resolved_mains
    )
    reviews = apply_review(pairs, id_by_source, rows, snapshots, main_by_id, context)
    review_ids = {
        p[side + "_candidate_id"] for p in reviews for side in ["left", "right"]
    }
    (stations, removed, id_by_source, main_by_id, snapshots) = make_catalogue(
        rows, context, groups, pairs, resolved_mains, review_ids
    )
    reviews = apply_review(pairs, id_by_source, rows, snapshots, main_by_id, context)
    clusters = review_groups(stations, reviews)
    validation = validate(stations, removed, rows, groups, pairs, id_by_source, context)
    stations_before_location_rule = len(stations)
    source_preferences = preference_audit(stations, previous_mains)
    assert all(
        (valid_source_coordinates(r["latitude"], r["longitude"]) for r in rows.values())
    ), "Source coordinates must pass step 2 before matching"
    location_removed = []
    excluded_ids = {r["candidate_id"] for r in location_removed}
    assert not any(
        (
            p["left_candidate_id"] in excluded_ids
            or p["right_candidate_id"] in excluded_ids
            for p in reviews
        )
    )
    clusters = review_groups(stations, reviews)
    validation.update(
        source_coordinate_eligibility_before_matching_verified=True,
        location_removed_station_entries=len(location_removed),
        cr2_dga_preference_verified=True,
    )
    for r in removed:
        p = pairs[tuple(json.loads(r["direct_main_pair_key"]))]
        r.update(
            {
                k: p.get(k, "")
                for k in [
                    "kge_status",
                    "kge_2009_min",
                    "kge_adequate_overlap",
                    "overlap_days",
                    "kge_review_band",
                ]
            }
        )
        r["kge_used_for_removal"] = p.get("kge_used_for_merging", False)
        r["kge_accepted_path_json"] = p.get("kge_accepted_path_json", "[]")
    review_ids = {r["left_candidate_id"] for r in reviews} | {
        r["right_candidate_id"] for r in reviews
    }
    review_all_ids = review_ids | {
        r["candidate_id"] for r in stations if r["location_review_required"]
    }
    review_stations = [r for r in stations if r["candidate_id"] in review_all_ids]
    countries = []
    for c in sorted({r["country"] for r in stations} | {r["country"] for r in rows0}):
        countries.append(
            dict(
                country=c,
                input_source_records=sum((r["country"] == c for r in rows0)),
                deduplicated_station_entries=sum((r["country"] == c for r in stations)),
                absorbed_source_records=sum((r["country"] == c for r in removed)),
                source_coordinate_filter_applied_before_matching=True,
                stations_with_identity_review=sum(
                    (
                        r["country"] == c and r["identity_review_required"]
                        for r in stations
                    )
                ),
                stations_with_location_review=sum(
                    (
                        r["country"] == c and r["location_review_required"]
                        for r in stations
                    )
                ),
                stations_in_review_table=sum(
                    (
                        r["country"] == c and r["candidate_id"] in review_all_ids
                        for r in stations
                    )
                ),
            )
        )
    for item in input_manifest["source_files"]:
        st = (ROOT / item["path"]).stat()
        assert (st.st_size, st.st_mtime_ns) == (item["bytes"], item["mtime_ns"])
    for item in input_manifest["metadata_inputs_current"]:
        assert (
            sha(ROOT / item["path"]) == item["sha256"]
        ), "Identity metadata changed while matching"
    front = [
        "candidate_id",
        "station_name",
        "country",
        "river",
        "latitude",
        "longitude",
        "drainage_area_km2",
        "drainage_area_reference_type",
        "main_source",
        "main_station_code",
        "main_source_station_key",
        "main_source_valid_measurement_days",
        "main_source_first_valid_observation",
        "main_source_last_valid_observation",
        "station_operational_status",
        "absorbed_source_count",
        "absorbed_sources",
        "absorbed_station_names",
        "identity_review_required",
        "identity_review_priority",
        "review_type",
        "review_priority",
        "review_cluster_id",
        "location_review_required",
        "area_review_required",
    ]
    stations = [
        dict(
            {k: r[k] for k in front}, **{k: v for (k, v) in r.items() if k not in front}
        )
        for r in stations
    ]
    review_stations = [r for r in stations if r["candidate_id"] in review_all_ids]
    pair_front = [
        "left_candidate_id",
        "right_candidate_id",
        "left_station_name",
        "right_station_name",
        "left_source",
        "right_source",
        "left_station_code",
        "right_station_code",
        "distance_km",
        "review_category",
        "review_priority",
        "basis",
        "kge_2009_min",
        "kge_status",
        "overlap_days",
        "reported_area_relative_difference_pct",
        "review_cluster_id",
    ]
    reviews = [
        dict(
            {k: p.get(k, "") for k in pair_front},
            **{k: v for (k, v) in p.items() if k not in pair_front},
        )
        for p in reviews
    ]
    evidence = [
        {
            k: v
            for (k, v) in p.items()
            if k not in {"left_metadata_json", "right_metadata_json"}
        }
        for p in pairs.values()
    ]
    tables = [
        (FINAL, stations, BASE),
        ("duplicates_removed", removed, DEDUP),
        ("duplicate_candidates_for_review", reviews, DEDUP),
        ("cr2_dga_source_preference_audit", source_preferences, DEDUP),
        ("review_stations", review_stations, DEDUP),
        ("review_groups", clusters, DEDUP),
        ("duplicate_pair_evidence", evidence, DEDUP),
        ("station_counts_by_country", countries, DEDUP),
    ]
    for name, data, destination in tables:
        save_verified_csv(destination / (name + ".csv"), data)
    summary = dict(
        local_provider_resolutions=sum((r["applied"] for r in local_audit)),
        kge_acceptance=kge_acceptance,
        method=VERSION,
        policy=POLICY,
        assessment_date=availability["assessment_date"],
        input_source_records=len(rows),
        station_identities=len(stations),
        stations_before_location_rule=stations_before_location_rule,
        removed_missing_coordinates_no_pair=len(location_removed),
        location_removed_source_records=sum(
            (r["source_record_count"] for r in location_removed)
        ),
        retained_source_records=len(rows)
        - sum((r["source_record_count"] for r in location_removed)),
        location_removed_product_records=sum(
            (r["product_record_count"] for r in location_removed)
        ),
        cr2_dga_groups_evaluated=len(source_preferences),
        main_source_changes=sum((r["main_source_changed"] for r in source_preferences)),
        final_selection_policy=json.loads(
            (BASE / "inputs/station_final_selection_policy.json").read_text()
        ),
        absorbed_source_records=len(removed),
        confirmed_multi_source_groups=sum(
            (r["absorbed_source_count"] > 0 for r in stations)
        ),
        review_source_pairs=len(reviews),
        review_station_identities=len(review_all_ids),
        identity_review_station_identities=len(review_ids),
        review_groups=len(clusters),
        stations_without_identity_review=len(stations) - len(review_ids),
        stations_needing_location_review=sum(
            (r["location_review_required"] for r in stations)
        ),
        stations_without_identity_or_location_review=len(stations)
        - len(review_all_ids),
        location_only_review_stations=len(review_all_ids - review_ids),
        all_proposed_source_pairs=len(pairs),
        kge_calculated_pairs=sum(
            (p.get("kge_2009_min") is not None for p in pairs.values())
        ),
        same_source_evidence_pairs=sum((p["same_source"] for p in pairs.values())),
        source_rule_screened_pairs=sum(
            (
                p["same_source"] or bool(json.loads(p["shared_group_sources_json"]))
                for p in pairs.values()
            )
        ),
        pairwise_group_merges_blocked=len(blocked),
        country_counts={
            r["country"]: r["deduplicated_station_entries"] for r in countries
        },
        original_product_records=sum((r["product_record_count"] for r in stations)),
        availability_applied_before_duplicates=True,
        no_discharge_values_merged=True,
        no_timestep_station_split=True,
    )
    implementation = [
        BASE / "inputs/local_provider_candidate_resolutions.json",
        Path(__file__).with_name("resolve_same_provider_local.py"),
        Path(__file__),
        Path(__file__).with_name("source_product_scope.py"),
        Path(__file__).with_name("final_station_rules.py"),
        Path(__file__).with_name("identify_station_duplicates.py"),
        Path(__file__).with_name("remove_confirmed_duplicates.py"),
        Path(__file__).with_name("rebuild_candidate_catalogue.py"),
        Path(__file__).with_name("compare_duplicate_discharge.py"),
        Path(__file__).with_name("table_io.py"),
    ]
    manifest = dict(
        filtered_station_file=str(
            relative_to_root(FILTERED / "stations_filtered_before_duplicates.csv")
        ),
        filtered_station_sha256=sha(
            FILTERED / "stations_filtered_before_duplicates.csv"
        ),
        availability_policy=availability["policy"],
        source_product_policy=json.loads(
            (BASE / "inputs/source_product_policy.json").read_text()
        ),
        duplicate_policy=POLICY,
        implementation=[
            dict(path=str(relative_to_root(p)), sha256=sha(p)) for p in implementation
        ],
        source_files=input_manifest["source_files"],
        metadata_inputs=input_manifest["metadata_inputs_current"],
    )
    (support / "summary.json").write_text(json.dumps(summary, indent=2))
    (support / "validation.json").write_text(json.dumps(validation, indent=2))
    (support / "input_manifest.json").write_text(json.dumps(manifest, indent=2))
    (support / "pair_metadata_and_group_decisions.json").write_text(
        jt(
            [
                dict(
                    source_pair_key=jt(pair),
                    pair_auto_qualified=p["pair_auto_qualified"],
                    same_confirmed_group=id_by_source[pair[0]] == id_by_source[pair[1]],
                    group_merge_blocked=p["group_merge_blocked"],
                )
                for (pair, p) in sorted(pairs.items())
            ]
        )
    )
    paths = [dest / (name + ".csv") for (name, _, dest) in tables if dest == DEDUP] + [
        support / "summary.json",
        support / "validation.json",
        support / "input_manifest.json",
        support / "pair_metadata_and_group_decisions.json",
    ]
    (DEDUP / "SHA256SUMS.txt").write_text(
        "".join((sha(p) + "  " + str(p.relative_to(DEDUP)) + "\n" for p in paths))
    )
    rootpaths = [
        BASE / "inputs/station_final_selection_policy.json",
        BASE / "inputs/pending_station_rules.json",
        BASE / "inputs/source_product_policy.json",
        BASE / (FINAL + ".csv"),
        BASE / "inputs/station_availability_policy.json",
        config,
    ]
    (BASE / "SHA256SUMS.txt").write_text(
        "".join((sha(p) + "  " + str(p.relative_to(BASE)) + "\n" for p in rootpaths))
    )
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
