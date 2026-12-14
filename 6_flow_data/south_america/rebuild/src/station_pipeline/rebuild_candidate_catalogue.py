"""Active workflow helpers; see ../../README.md for the selection policy."""

from config import PACKAGE, SUPPORT, WORK, PROJECT_ROOT, RAW_ROOT


from workflow_paths import relative_to_root
from collections import defaultdict
import gzip, json, math
from workflow_paths import ROOT, RAW
from identify_station_duplicates import read


def number(v):
    try:
        n = float(v)
        return n if math.isfinite(n) else None
    except (ValueError, TypeError):
        return None


def positive(v):
    n = number(v)
    return n if n is not None and n > 0 else None


def key(r):
    return r["dataset_group"] + "|" + r["station_id"]


def source_metadata(rows):
    wanted = {r["station_id"] for r in rows}
    metadata = defaultdict(list)
    path = RAW / "support/original_inventory_metadata.jsonl.gz"
    with gzip.open(path, "rt", encoding="utf-8") as f:
        for line in f:
            r = json.loads(line)
            if r["source_station_id"] in wanted:
                metadata[r["source_station_id"]].append(r)
    if any(r["source"].startswith("CAMELS") for r in rows):
        for r in read(
            ROOT / "CAMELS_REFERENCE/inventory/camels_updated_station_inventory.csv"
        ):
            sid = r["dataset"] + ":station:" + r["camels_station_id"]
            if sid in wanted:
                metadata[sid].append(
                    dict(
                        inventory_file="CAMELS_REFERENCE/inventory/camels_updated_station_inventory.csv",
                        metadata=json.loads(r["original_metadata_json"]),
                    )
                )
    for row in rows:
        if row.get("source_inventory_metadata_json"):
            metadata[row["station_id"]] = json.loads(
                row["source_inventory_metadata_json"]
            )
    return metadata


def area_values(r, metadata):
    values = []

    def add(v, unit, kind, field, path):
        if positive(v) is None:
            return
        item = dict(
            value=positive(v),
            unit=unit,
            kind=kind,
            source_station_key=key(r),
            field=field,
            path=path,
        )
        if item not in values:
            values.append(item)

    for record in metadata.get(r["station_id"], []):
        m = record["metadata"]
        path = record["inventory_file"]
        for field in [
            "catchment_area_km2",
            "AreaDrenagem",
            "catchmentSurfaceArea",
            "site_surface_bv",
            "surface_bv",
            "drainage_area_km2",
            "area_ana",
        ]:
            if field in m:
                add(m[field], "km2", "reported", field, path)
        if "area_gsim" in m:
            add(m["area_gsim"], "km2", "existing_delineation", "area_gsim", path)
        if r["source"] == "CAMELS-CL" and "area_km2" in m:
            add(
                m["area_km2"],
                "km2",
                "existing_delineation",
                "area_km2",
                m.get("attributes_file", path),
            )
        if r["source"] == "SNIH" and "area_source" in m:
            add(m["area_source"], "Unknown", "unit_unconfirmed", "area_source", path)
    if positive(r["drainage_area_km2"]) is not None:
        value = positive(r["drainage_area_km2"])
        if not any((v["unit"] == "km2" and v["value"] == value for v in values)):
            add(
                value,
                "km2",
                (
                    "reference_unspecified"
                    if r["source"].startswith("CAMELS")
                    else "reported"
                ),
                "drainage_area_km2",
                str(relative_to_root(RAW / (r["dataset_group"] + "_raw_stations.csv"))),
            )
    return values


def statistic(j):
    p = j["product"].lower()
    if "minimum" in p or "daily_min" in p:
        return "minimum"
    if "maximum" in p or "daily_max" in p:
        return "maximum"
    if "instantaneous" in p:
        return "instantaneous"
    if "mean" in p or "vazaomedia" in p:
        return "mean"
    return "undocumented"


def kind(r, j):
    p = j["product"].lower()
    if "vazaonatural" in p:
        return "naturalized"
    if r["source"] == "ONS" and (
        "reservoir" in p or r["station_code"].startswith("R_")
    ):
        return "reservoir_component"
    return "discharge_statistic_or_observation"
