"""Give every ANA Peru catalogue entry an independent source identity.

Reported station codes are descriptive aliases, never grouping keys. A downloaded
configuration is assigned once to the unique explicitly linked catalogue entry
whose reported code, normalized name and exported coordinates all match exactly.
Other catalogue IDs referring to that configuration remain documented aliases;
they do not receive a second copy of the observations. Raw files stay immutable.
"""

from config import PACKAGE, SUPPORT, WORK, PROJECT_ROOT, RAW_ROOT


from pathlib import Path
from collections import defaultdict, Counter
import csv, gzip, hashlib, json, re, unicodedata

VERSION = "ana_catalogue_identity_exact_product_metadata_v1"
V2 = WORK
ROOT = RAW_ROOT
INVENTORY = ROOT / "SENAMHI_PERU/historical/inventory"
csv.field_size_limit(50000000)


def read(p):
    with p.open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def jt(x):
    return json.dumps(x, ensure_ascii=False, separators=(",", ":"))


def norm(s):
    return re.sub(
        r"[^a-z0-9]+",
        " ",
        "".join(
            c
            for c in unicodedata.normalize("NFKD", s.casefold())
            if not unicodedata.combining(c)
        ),
    ).strip()


def source_key(cid):
    return f"local_datasets|ANA_PERU:catalogue:{cid}"


def coordinate(r):
    return (float(r["latitude"]), float(r["longitude"]))


def write(p, rows):
    p.parent.mkdir(parents=True, exist_ok=True)
    fields = list(dict.fromkeys(k for r in rows for k in r)) or ["status"]
    with p.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


def assignments():
    catalogue = read(INVENTORY / "ana_hydrometric_stations.csv")
    configs = read(INVENTORY / "daily_mean_series_inventory.csv")
    by_id = {r["ana_station_id"]: r for r in catalogue}
    assert len(by_id) == len(catalogue)
    ownership = {}
    for c in configs:
        linked = c["ana_station_ids"].split(";")
        candidates = [
            by_id[k]
            for k in linked
            if k in by_id
            and by_id[k]["station_code"] == c["station_code"]
            and norm(by_id[k]["station_name"]) == norm(c["station_name"])
            and coordinate(by_id[k]) == coordinate(c)
        ]
        assert (
            len(candidates) == 1
        ), f"Configuration {c['config_id']} has no unique exact source metadata match"
        assert c["config_id"] not in ownership
        ownership[c["config_id"]] = candidates[0]["ana_station_id"]
    return catalogue, configs, ownership


def preserve_reviews():
    """Freeze the review context once; never replace the user's original export."""
    for g in ("daily", "subdaily"):
        root = V2 / "inputs/manual_review" / g
        target = root / "original_review_context_before_peru_fix.json.gz"
        if not target.exists():
            frozen = json.loads(
                gzip.decompress((root / "automatic_state.json.gz").read_bytes())
            )
            data = dict(
                review_payload=frozen["review_payload"],
                export_sha256=hashlib.sha256(
                    (root / "source-choices.csv").read_bytes()
                ).hexdigest(),
            )
            target.write_bytes(gzip.compress(jt(data).encode(), mtime=0))
    (V2 / "inputs/peru_identity_correction").mkdir(parents=True, exist_ok=True)


def correct(rows):
    old = {k: r for k, r in rows.items() if r["source"] == "ANA_PERU"}
    if not old or all(r.get("peru_identity_policy") == VERSION for r in old.values()):
        return rows
    preserve_reviews()
    catalogue, configs, owners = assignments()
    by_id = {r["ana_station_id"]: r for r in catalogue}
    by_config = {r["config_id"]: r for r in configs}
    jobs = {}
    legacy_by_catalogue = defaultdict(set)
    for key, r in old.items():
        for cid in json.loads(r.get("ana_catalogue_ids_json") or "[]"):
            legacy_by_catalogue[cid].add(key)
        for job in r["_base_jobs"] + r["_new_jobs"]:
            m = re.search(r":config=([^:]+)", job["product"])
            assert m, job
            cid = m[1]
            assert (
                cid not in jobs
            ), "A configuration was already attached to multiple legacy rows"
            assert cid in owners
            jobs[cid] = (key, job)
    by_owner = defaultdict(list)
    for c in configs:
        by_owner[owners[c["config_id"]]].append(c)
    result = {k: r for k, r in rows.items() if r["source"] != "ANA_PERU"}
    crosswalk = []
    joblinks = []
    entity_audit = []
    cat_path = "SENAMHI_PERU/historical/inventory/ana_hydrometric_stations.csv"
    cfg_path = "SENAMHI_PERU/historical/inventory/daily_mean_series_inventory.csv"
    for c in catalogue:
        cid = c["ana_station_id"]
        key = source_key(cid)
        conf = by_owner[cid]
        legacy = sorted(
            legacy_by_catalogue[cid]
            | {jobs[x["config_id"]][0] for x in conf if x["config_id"] in jobs}
        )
        assert legacy
        proto = dict(old[legacy[0]])
        relevant = [x for x in conf if x["config_id"] in jobs]
        providers = sorted({x["provider"] for x in conf})
        aliases = sorted(
            {x for q in conf for x in q["station_code_aliases"].split(";") if x}
        )
        alias_ids = sorted(
            {x for q in conf for x in q["ana_station_ids"].split(";") if x != cid}
        )
        meta = [
            dict(
                source_station_id=f"ANA_PERU:catalogue:{cid}",
                inventory_file=cat_path,
                metadata=c,
            )
        ]
        meta += [
            dict(
                source_station_id=f"ANA_PERU:catalogue:{cid}",
                inventory_file=cfg_path,
                metadata=q,
            )
            for q in conf
        ]
        river = next(
            (
                q.get("river_source", "")
                .removeprefix("Río:")
                .removeprefix("Rio:")
                .strip()
                for q in conf
                if norm(q.get("river_source", "")) not in ("", "rio")
            ),
            "",
        )
        if not norm(river):
            river = ""
        status = (
            "Operational"
            if c.get("status_icon", "").endswith("_funciona")
            else (
                "Not operational"
                if c.get("status_icon", "").endswith("_cerrado")
                else "Unknown"
            )
        )
        proto.update(
            station_id=f"ANA_PERU:catalogue:{cid}",
            source_station_key=key,
            station_code=cid,
            national_station_code="",
            reported_station_code=c["station_code"],
            source_identifier_type="ANA catalogue ID",
            ana_catalogue_id=cid,
            station_name=c["station_name"],
            country="Peru",
            latitude=c["latitude"],
            longitude=c["longitude"],
            river=river,
            elevation_m=next(
                (
                    q.get("elevation_m_source", "")
                    for q in conf
                    if q.get("elevation_m_source")
                ),
                "",
            ),
            drainage_area_km2="",
            station_type=c["record_kind"],
            entity_type="station",
            inventory_status=status,
            operational_inventory_evidence=status == "Operational",
            inactive_inventory_evidence=status == "Not operational",
            status_evidence_json=jt(
                {"catalogue_id": cid, "status_icon": c.get("status_icon", "")}
            ),
            metadata_status_variants_json=jt([status]),
            inventory_record_dates_json=jt(
                {
                    "start": sorted(
                        {q.get("start", "") for q in conf if q.get("start")}
                    ),
                    "end": sorted({q.get("end", "") for q in conf if q.get("end")}),
                }
            ),
            source_files_json=jt([jobs[q["config_id"]][1]["path"] for q in relevant]),
            download_status_evidence_json=jt(
                [
                    {
                        "config_id": q["config_id"],
                        "path": jobs[q["config_id"]][1]["path"],
                    }
                    for q in relevant
                ]
            ),
            inventory_status_labels="status_icon=" + c.get("status_icon", ""),
            metadata_coordinate_conflict=False,
            coordinate_variants_json=jt([list(coordinate(c))]),
            alternate_names_json=jt([c["station_name"]]),
            ana_catalogue_ids_json=jt([cid]),
            ana_configuration_ids_json=jt([q["config_id"] for q in conf]),
            ana_active_configuration_ids_json=jt([q["config_id"] for q in relevant]),
            ana_original_providers_json=jt(providers),
            ana_station_code_aliases_json=jt(aliases or [c["station_code"]]),
            ana_catalogue_alias_ids_json=jt(alias_ids),
            ana_legacy_source_station_keys_json=jt(legacy),
            source_inventory_metadata_json=jt(meta),
            peru_identity_policy=VERSION,
            inventory_files=";".join([cat_path] + ([cfg_path] if conf else [])),
            inventory_files_json=jt([cat_path] + ([cfg_path] if conf else [])),
            _base_jobs=[dict(jobs[q["config_id"]][1]) for q in relevant],
            _new_jobs=[],
            series_definitions_json=jt([jobs[q["config_id"]][1] for q in relevant]),
            first_observation="",
            last_observation="",
            numeric_value_rows="",
            missing_or_nonnumeric_rows="",
            invalid_date_rows="",
            negative_value_rows="",
            zero_value_rows="",
            future_value_rows="",
            duplicate_daily_date_rows="",
            explicit_invalid_quality_rows="",
            before_station_start_rows="",
            source_quality_counts_json="{}",
            monthly_numeric_months="",
            parent_site_id="",
            external_station_id="",
        )
        result[key] = proto
        for q in conf:
            cfg = q["config_id"]
            oldkey = jobs[cfg][0] if cfg in jobs else ""
            joblinks.append(
                dict(
                    config_id=cfg,
                    ana_catalogue_id=cid,
                    new_source_station_key=key,
                    old_source_station_key=oldkey,
                    reported_station_code=q["station_code"],
                    station_name=q["station_name"],
                    operator=q["provider"],
                    latitude=q["latitude"],
                    longitude=q["longitude"],
                    explicitly_linked_catalogue_ids=q["ana_station_ids"],
                    catalogue_alias_ids_json=jt(
                        [x for x in q["ana_station_ids"].split(";") if x != cid]
                    ),
                    active_product_in_previous_scope=cfg in jobs,
                    assignment_basis="Exact explicitly linked catalogue ID, reported code, normalized name and export coordinates",
                )
            )
        entity_audit.append(
            dict(
                ana_catalogue_id=cid,
                new_source_station_key=key,
                reported_station_code=c["station_code"],
                station_name=c["station_name"],
                latitude=c["latitude"],
                longitude=c["longitude"],
                assigned_configuration_ids_json=jt([q["config_id"] for q in conf]),
                active_configuration_ids_json=jt([q["config_id"] for q in relevant]),
                alias_catalogue_ids_json=jt(alias_ids),
                legacy_source_station_keys_json=jt(legacy),
            )
        )
        for oldkey in legacy:
            crosswalk.append(
                dict(
                    old_source_station_key=oldkey,
                    new_source_station_key=key,
                    ana_catalogue_id=cid,
                    reported_station_code=c["station_code"],
                    station_name=c["station_name"],
                    owns_active_product=bool(relevant),
                    active_configuration_ids_json=jt(
                        [q["config_id"] for q in relevant]
                    ),
                )
            )
    assert sum(
        len(r["_base_jobs"]) for r in result.values() if r["source"] == "ANA_PERU"
    ) == len(jobs)
    assert len([r for r in result.values() if r["source"] == "ANA_PERU"]) == len(
        catalogue
    )
    write(V2 / "audit/peru_ana_catalogue_identity_audit.csv", entity_audit)
    write(V2 / "audit/peru_configuration_identity_crosswalk.csv", joblinks)
    write(V2 / "audit/peru_source_identity_crosswalk.csv", crosswalk)
    groups = defaultdict(list)
    for c in catalogue:
        groups[c["station_code"]].append(c)
    collisions = [
        dict(
            reported_station_code=code,
            catalogue_entries=len(items),
            catalogue_ids_json=jt([r["ana_station_id"] for r in items]),
            station_names_json=jt([r["station_name"] for r in items]),
            placeholder_code=code in ("", "-", "0"),
        )
        for code, items in groups.items()
        if len(items) > 1
    ]
    write(V2 / "audit/peru_reused_reported_codes.csv", collisions)
    audit_other = []
    global_products = {}
    for key, r in result.items():
        if r["country"] != "Peru" or r["source"] == "ANA_PERU":
            continue
        js = r["_base_jobs"] + r["_new_jobs"]
        signatures = [(j["path"], j["product"], j["value_column"]) for j in js]
        assert len(signatures) == len(set(signatures))
        for sig in signatures:
            provider_sig = (r["source"],) + tuple(sig)
            assert provider_sig not in global_products, (
                provider_sig,
                key,
                global_products.get(provider_sig),
            )
            global_products[provider_sig] = key
        audit_other.append(
            dict(
                source=r["source"],
                source_station_key=key,
                station_code=r["station_code"],
                station_name=r["station_name"],
                downloaded_product_count=len(js),
                coordinate_variants_json=r["coordinate_variants_json"],
                repeated_product_associations=False,
                action="Existing provider identifier preserved; no ANA reported-code grouping used",
            )
        )
    write(V2 / "audit/peru_other_provider_identity_audit.csv", audit_other)
    report = dict(
        passed=True,
        policy=VERSION,
        old_ana_source_entries=len(old),
        ana_catalogue_entries=len(catalogue),
        downloaded_configurations=len(configs),
        active_product_definitions_preserved=len(jobs),
        unique_product_owners=len(set(owners.values())),
        configurations_with_ambiguous_owner=0,
        all_configuration_metadata_matched_exactly=True,
        nonplaceholder_reused_reported_codes=sum(
            not r["placeholder_code"] for r in collisions
        ),
        original_files_unchanged=True,
        other_peru_source_entries_checked=len(audit_other),
        other_peru_sources=dict(Counter(r["source"] for r in audit_other)),
        other_peru_product_associations_unique=True,
        alias_policy="Additional catalogue references are retained as aliases; a configuration is assigned once to its exact exported identity, never duplicated by alias",
    )
    (V2 / "audit/peru_identity_correction_summary.json").write_text(
        json.dumps(report, indent=2)
    )
    return result


def original_review_pairs(dataset):
    root = V2 / "inputs/manual_review" / dataset
    context = root / "original_review_context_before_peru_fix.json.gz"
    if not context.exists():
        return []
    old = json.loads(gzip.decompress(context.read_bytes()))["review_payload"]
    by_id = {p["id"]: p for p in old["pairs"]}
    original_export = root / "original_source_choices_before_peru_fix.csv"
    if not original_export.exists():
        __import__("shutil").copy2(root / "source-choices.csv", original_export)
    exports = read(original_export)
    cross = defaultdict(set)
    p = V2 / "audit/peru_source_identity_crosswalk.csv"
    if p.exists():
        for r in read(p):
            if r["owns_active_product"] == "True":
                cross[r["old_source_station_key"]].add(r["new_source_station_key"])
    jobs = (
        {
            r["config_id"]: r
            for r in read(V2 / "audit/peru_configuration_identity_crosswalk.csv")
        }
        if p.exists()
        else {}
    )
    seen = {}
    out = []
    for r in exports:
        chosen = old["products"].get(r.get("series_id"), {})
        config = re.search(r":config=([^:]+)", chosen.get("product", ""))
        for d in json.loads(r["pair_decisions_json"]):
            if d["pair_id"] in seen:
                assert seen[d["pair_id"]] == d
                continue
            seen[d["pair_id"]] = d
            q = by_id[d["pair_id"]]
            translated = []
            for side in ["left", "right"]:
                key = q[side + "_source_station_key"]
                if key.startswith("local_datasets|ANA_PERU:"):
                    candidates = cross[key]
                    if len(candidates) == 1:
                        key = next(iter(candidates))
                    elif config and chosen.get("source_key") == key:
                        key = jobs[config[1]]["new_source_station_key"]
                    else:
                        raise AssertionError(
                            "Ambiguous legacy reviewed ANA identity: " + key
                        )
                translated.append(key)
            main = d.get("main_source_key", "")
            if main:
                oldmain = main
                for side, k in zip(["left", "right"], translated):
                    if q[side + "_source_station_key"] == oldmain:
                        main = k
            out.append(
                dict(
                    original_pair_id=d["pair_id"],
                    left=translated[0],
                    right=translated[1],
                    decision=d["decision"],
                    main=main,
                    details=d,
                    export_row=r,
                    chosen_product=chosen,
                    original_left=q["left_source_station_key"],
                    original_right=q["right_source_station_key"],
                )
            )
    return out


@__import__("functools").lru_cache(maxsize=2)
def keep_separate_pairs(dataset):
    if not (V2 / "audit/peru_identity_correction_summary.json").exists():
        return set()
    return {
        tuple(sorted((r["left"], r["right"])))
        for r in original_review_pairs(dataset)
        if r["decision"] == "keep_separate"
    }
