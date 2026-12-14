"""Replay reviewed physical gauges after ANA identity normalization, without broadening choices."""

from config import PACKAGE, SUPPORT, WORK, PROJECT_ROOT, RAW_ROOT


import csv, gzip, hashlib, json
from pathlib import Path
from peru_station_identity import original_review_pairs
from availability_by_timestep import jt as canonical_json


def prepare(v2, dataset, state, source_rows, previous_index):
    root = v2 / "inputs/manual_review" / dataset
    original_records = [dict(r) for r in previous_index.values() if r.get("sha256")]
    rows = {r["source_station_key"]: r for r in source_rows}
    source_to_group = {
        k: r["candidate_id"]
        for r in state["stations"]
        for k in json.loads(r["confirmed_source_station_keys_json"])
    }
    nominations = {
        tuple(sorted((p["left_source_station_key"], p["right_source_station_key"]))): p
        for p in state["tables"]["duplicate_candidates_for_review"]
    }
    evidence = {
        tuple(sorted((p["left_source_station_key"], p["right_source_station_key"]))): p
        for p in state["tables"]["duplicate_pair_evidence"]
    }
    decisions, selected, migration = {}, {}, []
    archived = []
    for old in original_review_pairs(dataset):
        keys = tuple(sorted((old["left"], old["right"])))
        if not all(k in rows for k in keys):
            archived.append(
                dict(
                    original_pair_id=old["original_pair_id"],
                    decision=old["decision"],
                    reason="Reviewed source no longer passes independent availability",
                    source_keys=list(keys),
                )
            )
            continue
        p = dict(evidence[keys])
        p["source_pair_key"] = json.dumps(
            list(keys), ensure_ascii=False, separators=(",", ":")
        )
        nominations[keys] = p
        pid = hashlib.sha256(p["source_pair_key"].encode()).hexdigest()[:20]
        d = dict(old["details"], pair_id=pid, main_source_key=old["main"])
        decisions[keys] = d
        migration.append(
            dict(
                original_pair_id=old["original_pair_id"],
                pair_id=pid,
                original_left=old["original_left"],
                original_right=old["original_right"],
                left_source_station_key=keys[0],
                right_source_station_key=keys[1],
                decision=d["decision"],
                main_source_station_key=old["main"],
                status="Reapplied to the same physical gauge",
            )
        )
        if d["decision"] == "merge":
            mk = old["main"]
            oldjob = old["chosen_product"]["definition"]
            matches = [
                j
                for j in json.loads(rows[mk]["series_definitions_json"])
                if all(
                    j.get(f) == oldjob.get(f)
                    for f in ["path", "product", "value_column", "date_column"]
                )
            ]
            assert len(matches) == 1, (mk, matches)
            j = matches[0]
            sid = hashlib.sha256(canonical_json([mk, j, dataset]).encode()).hexdigest()[
                :24
            ]
            selected[keys] = dict(
                old["export_row"],
                main_source_station_key=mk,
                metadata_source_station_key=mk,
                series_id=sid,
            )
            previous_index[sid] = dict(
                series_id=sid,
                source_station_key=mk,
                timestep=dataset,
                product=j["product"],
                path=f"{rows[mk]['source']}/{sid}.csv.gz",
                valid_measured_dates=j["assigned_valid_measurement_days"],
            )
            migration[-1].update(
                original_selected_series_id=old["chosen_product"]["id"],
                selected_series_id=sid,
                selected_configuration=j["product"],
            )
    # Later decisions are separate immutable supplements; never overwrite the
    # original exports or reinterpret their ANA catalogue identity migration.
    supplemental = root / "additional-source-choices.csv"
    if supplemental.exists():
        with supplemental.open(encoding="utf-8-sig", newline="") as stream:
            extra = list(csv.DictReader(stream))
        for r in extra:
            assert r["dataset_option"] == dataset and r["choice_status"] == "chosen"
            mk = r["main_source_station_key"]
            assert r["metadata_source_station_key"] == mk
            kk = {mk} | set(json.loads(r["absorbed_source_station_keys_json"]))
            assert len(kk) == 2 and kk <= rows.keys()
            keys = tuple(sorted(kk))
            assert (
                keys in evidence
            ), "Supplement does not belong to a nominated provider pair"
            p = dict(evidence[keys])
            p["source_pair_key"] = json.dumps(
                list(keys), ensure_ascii=False, separators=(",", ":")
            )
            pid = hashlib.sha256(p["source_pair_key"].encode()).hexdigest()[:20]
            ds = json.loads(r["pair_decisions_json"])
            assert (
                len(ds) == 1
                and ds[0]["pair_id"] == pid
                and ds[0]["decision"] == "merge"
                and ds[0]["main_source_key"] == mk
            )
            assert (
                keys not in decisions
            ), "Supplement conflicts with an original reviewed pair"
            jobs = [
                j
                for j in json.loads(rows[mk]["series_definitions_json"])
                if j["product"] == r["product"]
            ]
            assert len(jobs) == 1
            j = jobs[0]
            sid = hashlib.sha256(canonical_json([mk, j, dataset]).encode()).hexdigest()[
                :24
            ]
            nominations[keys] = p
            decisions[keys] = dict(ds[0])
            selected[keys] = dict(r, series_id=sid)
            previous_index.setdefault(
                sid,
                dict(
                    series_id=sid,
                    source_station_key=mk,
                    timestep=dataset,
                    product=j["product"],
                    path=f"{rows[mk]['source']}/{sid}.csv.gz",
                    valid_measured_dates=j["assigned_valid_measurement_days"],
                ),
            )
            migration.append(
                dict(
                    original_pair_id=pid,
                    pair_id=pid,
                    original_left=keys[0],
                    original_right=keys[1],
                    left_source_station_key=keys[0],
                    right_source_station_key=keys[1],
                    decision="merge",
                    main_source_station_key=mk,
                    selected_series_id=sid,
                    status="Applied subsequent exported source choice; original decisions preserved",
                )
            )
        state["supplemental_choice_sha256"] = hashlib.sha256(
            supplemental.read_bytes()
        ).hexdigest()

    # Expected components include the refreshed automatic groups and all explicit positive decisions.
    parent = {k: k for k in rows}

    def find(k):
        while parent[k] != k:
            k = parent[k]
        return k

    def link(a, b):
        parent[find(b)] = find(a)

    for r in state["stations"]:
        kk = json.loads(r["confirmed_source_station_keys_json"])
        for k in kk[1:]:
            link(kk[0], k)
    for keys, d in decisions.items():
        if d["decision"] == "merge":
            link(*keys)
    fingerprint = hashlib.sha256(
        (dataset + state["filtered_sha256"] + "peru_review_identity_v1").encode()
    ).hexdigest()
    exports = []
    payload_pairs = []
    for keys, p in sorted(nominations.items()):
        pid = hashlib.sha256(p["source_pair_key"].encode()).hexdigest()[:20]
        d = decisions.get(keys, dict(pair_id=pid, decision="pending"))
        r = selected.get(
            keys,
            dict(
                dataset_option=dataset,
                choice_status=(
                    "keep_separate" if d["decision"] == "keep_separate" else "pending"
                ),
            ),
        )
        r = dict(
            r,
            dataset_option=dataset,
            dataset_fingerprint=fingerprint,
            pair_decisions_json=json.dumps([d]),
            group_id=pid,
        )
        if d["decision"] == "merge":
            r["identity_node_ids_json"] = json.dumps(
                sorted(
                    {
                        source_to_group[k]
                        for k in rows
                        if find(k) == find(r["main_source_station_key"])
                    }
                )
            )
        exports.append(r)
        payload_pairs.append(dict(id=pid, **p))
    state["tables"]["duplicate_candidates_for_review"] = list(nominations.values())
    state["review_payload"] = dict(
        dataset=dataset, fingerprint=fingerprint, pairs=payload_pairs
    )
    state["peru_identity_migration"] = True
    state.setdefault("original_product_records", original_records)
    fields = list(dict.fromkeys(k for r in exports for k in r))
    with (root / "resolved_peru_source_choices.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(exports)
    audit = v2 / "stations" / dataset / "audit"
    audit.mkdir(exist_ok=True)
    (audit / "peru_review_decision_migration.json").write_text(
        json.dumps(
            dict(
                applied=migration,
                archived=archived,
                original_decisions=len(migration) + len(archived),
            ),
            indent=2,
        )
    )
    return exports, previous_index
