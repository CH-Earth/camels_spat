"""Resolve explicitly nominated remaining pairs in favour of their original local provider."""

from config import PACKAGE, SUPPORT, WORK, PROJECT_ROOT, RAW_ROOT


import json
from itertools import combinations
from identify_station_duplicates import similar_name, name_score, distance, xy
from workflow_paths import BASE, DEDUP


def agency(r):
    s = r["source"]
    a = {
        "HIDROWEB": "ANA_BR",
        "CAMELS-BR": "ANA_BR",
        "DGA": "DGA_CL",
        "CR2": "DGA_CL",
        "CAMELS-CL": "DGA_CL",
        "IDEAM": "IDEAM_CO",
        "CAMELS-COL": "IDEAM_CO",
        "SENAMHI_PERU": "SENAMHI_PE",
        "CAMELS-PE": "SENAMHI_PE",
        "SNIH": "RHN_AR",
        "INA": "INA_AR",
    }.get(s, "")
    if a or s != "GRDC":
        return a
    t = r.get("grdc_original_data_owner", "").casefold()
    return next(
        (
            a
            for (term, a) in [
                ("national water agency (ana)", "ANA_BR"),
                ("general de aguas", "DGA_CL"),
                ("ideam", "IDEAM_CO"),
                ("senamhi", "SENAMHI_PE"),
                ("snih", "RHN_AR"),
                ("instituto nacional del agua", "INA_AR"),
            ]
            if term in t
        ),
        "",
    )


def eligible(local, external, context):
    (a, b) = (local["source_station_key"], external["source_station_key"])
    d = distance(local, external)
    if local["dataset_group"] != "local_datasets" or external["dataset_group"] not in {
        "camels",
        "grdc",
    }:
        return False
    if (
        not agency(local)
        or agency(local) != agency(external)
        or int(local["valid_measurement_days"])
        < int(external["valid_measurement_days"])
    ):
        return False
    if local["country"] != external["country"] or d is None:
        return False
    (ta, tb) = (context[a]["tokens"], context[b]["tokens"])
    return (
        bool(ta & tb)
        and d <= 20
        or (
            similar_name(local["station_name"])
            == similar_name(external["station_name"])
            and bool(similar_name(local["station_name"]))
            and (d <= 10)
        )
        or (
            xy(local) == xy(external)
            and name_score(local["station_name"], external["station_name"]) >= 0.9
        )
    )


def protected(members, rows, context):
    if len({rows[k]["source"].strip().casefold() for k in members}) != len(members):
        return True
    for a, b in combinations(sorted(members), 2):
        (ta, tb) = (context[a]["tokens"], context[b]["tokens"])
        for ns in {n for (n, _) in ta} & {n for (n, _) in tb}:
            if not {v for (n, v) in ta if n == ns} & {v for (n, v) in tb if n == ns}:
                return True
    return False


def apply(rows, context, groups, pairs, pair_metadata, add_comparisons):
    path = BASE / "inputs/local_provider_candidate_resolutions.json"
    decisions = json.loads(path.read_text())["resolutions"] if path.exists() else []
    audit = []
    mains = {}
    for item in decisions:
        record = dict(item, applied=False)
        if not set(item["member_source_keys"]) <= rows.keys():
            record["reason"] = "A nominated source no longer passes eligibility"
            audit.append(record)
            continue
        (a, b) = (item["local_source_key"], item["external_source_key"])
        roots = {groups.find(k) for k in item["member_source_keys"]}
        members = set().union(*(groups.members[r] for r in roots))
        if (
            not eligible(rows[a], rows[b], context)
            or protected(members, rows, context)
            or int(rows[a]["valid_measurement_days"])
            < max((int(rows[k]["valid_measurement_days"]) for k in members))
        ):
            record["reason"] = (
                "Current provider, identity, protected-ID or coverage checks failed"
            )
            audit.append(record)
            continue
        for x, y in combinations(sorted(members), 2):
            if (x, y) not in pairs:
                pairs[x, y] = pair_metadata(x, y, rows, context)
                add_comparisons({(x, y): pairs[x, y]}, rows)
            p = pairs[x, y]
            if not p["pair_auto_qualified"]:
                p.update(
                    local_provider_resolution=True,
                    local_provider_resolution_id=item["resolution_id"],
                    pair_auto_qualified=True,
                )
                routes = json.loads(p["matching_routes_json"])
                routes.append("same_original_provider_local_record_not_shorter")
                p["matching_routes_json"] = json.dumps(routes)
                p[
                    "basis"
                ] += "; User rule: documented original provider matches; local record is not shorter; main and absorbed products preserved"
        for k in sorted(members):
            groups.link(a, k)
        record.update(
            applied=True,
            current_member_source_keys=sorted(members),
            local_valid_days=int(rows[a]["valid_measurement_days"]),
            external_valid_days=int(rows[b]["valid_measurement_days"]),
            reason="Existing candidate identity resolved by original-provider and nonshorter local record rule",
        )
        mains[tuple(sorted(members))] = (a, item["resolution_id"])
        audit.append(record)
    (DEDUP / "support/local_provider_resolution_audit.json").write_text(
        json.dumps(audit, indent=2) + "\n"
    )
    return (mains, audit)
