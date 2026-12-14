"""Build CAMELS-SPAT metadata from independently rebuilt SA catalogues.

This bridge does not merge observations, choose an undocumented product, infer
an observation clock, or count measured dates as complete hourly coverage.
"""

from pathlib import Path
import argparse
import csv
import hashlib
import json
import math
import os
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent / "rebuild/src"))
from config import SETTINGS

COUNTRIES = {
    "Argentina": "ARG", "Brazil": "BRA", "Chile": "CHL",
    "Colombia": "COL", "Ecuador": "ECU", "French Guiana": "GUF",
    "Paraguay": "PRY", "Peru": "PER", "Uruguay": "URY", "Venezuela": "VEN",
}
BASE_FIELDS = [
    "Country", "Station_id", "Station_name", "Station_lat", "Station_lon",
    "Station_source", "Outlet_lat", "Outlet_lon", "Outlet_source",
    "Mapped_lat", "Mapped_lon", "Manual_lat", "Manual_lon",
    "Manual_outlet_location", "Basin_area_km2", "Ref_area_1_src", "Ref_area_1_km2",
    "Ref_area_2_src", "Ref_area_2_km2", "Ref_shape", "Ref_shape_source",
    "Ref_shape_area_km2", "Ref_and_new_shape_fractional_overlap",
]


def read(path):
    with Path(path).open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def safe_id(value):
    if not value or value in {".", ".."} or "/" in value or "\\" in value:
        raise ValueError(f"Invalid station identifier: {value!r}")
    return value


def index(rows, key):
    result = {r[key]: r for r in rows}
    if len(result) != len(rows):
        raise ValueError(f"Repeated {key} in catalogue")
    return result


def build_tables(release):
    """Construct tables in memory; one metadata row per unique outlet."""
    release = Path(release).resolve()
    outlets = index(read(release / "delineation/stations.csv"), "site_id")
    cross = read(release / "delineation/station_crosswalk.csv")
    stations = {g: index(read(release / g / "stations.csv"), "site_id") for g in ["daily", "subdaily"]}
    products = {g: read(release / g / "products.csv") for g in stations}
    links, linked, main_products, outlet_for_station = {}, set(), {}, {}
    for row in cross:
        group, sid, oid = row["timestep"], row["site_id"], row["delineation_site_id"]
        if group not in stations or sid not in stations[group] or oid not in outlets:
            raise ValueError("Crosswalk refers to a missing station or outlet")
        if (group, sid) in linked or (oid, group) in links:
            raise ValueError("Ambiguous station-to-outlet crosswalk")
        linked.add((group, sid))
        outlet_for_station[group, sid] = oid
        links[oid, group] = stations[group][sid]
    if linked != {(g, sid) for g in stations for sid in stations[g]}:
        raise ValueError("Crosswalk does not cover every station")
    product_links = []
    for group, rows in products.items():
        index(rows, "product_id")
        for p in rows:
            if p["site_id"] not in stations[group]:
                raise ValueError("Product refers to a missing station")
            if p["source_role"] == "main":
                main_products.setdefault((group, p["site_id"]), []).append(p)
            oid = outlet_for_station[group, p["site_id"]]
            product_links.append(dict(timestep=group, outlet_site_id=oid, **p))
    result, unavailable = [], []
    for oid, outlet in outlets.items():
        safe_id(oid)
        lat, lon = float(outlet["latitude"]), float(outlet["longitude"])
        if not math.isfinite(lat) or not math.isfinite(lon) or abs(lat) > 90 or abs(lon) > 180:
            raise ValueError(f"Invalid coordinates: {oid}")
        if outlet["country"] not in COUNTRIES:
            raise ValueError(f"Unsupported country: {outlet['country']}")
        row = dict.fromkeys(BASE_FIELDS, "")
        row.update(
            Country=COUNTRIES[outlet["country"]], Station_id=oid, site_id=oid,
            Station_name=outlet["name"], Station_lat=outlet["latitude"],
            Station_lon=outlet["longitude"], Station_source=outlet["main_source"],
            Outlet_lat=-999, Outlet_lon=-999, Mapped_lat=-999, Mapped_lon=-999,
            Manual_lat=-999, Manual_lon=-999, Manual_outlet_location="n/a",
            Basin_area_km2=-999,
            Ref_area_1_src=f"Reported drainage area ({outlet['main_source']})" if outlet["drainage_area_km2"] else "",
            Ref_area_1_km2=outlet["drainage_area_km2"],
            Ref_shape="no", Ref_shape_area_km2=-999,
            Ref_and_new_shape_fractional_overlap=-1,
            source_country=outlet["country"],
            flow_availability_resolution="measured_date",
            flow_obs_missing_daily="", flow_obs_missing_hourly="",
            metadata_stage="curated_sources_before_temporal_standardization",
        )
        for group, prefix in [("daily", "dv"), ("subdaily", "iv")]:
            station = links.get((oid, group))
            row[f"has_{group}"] = station is not None
            row[f"{group}_site_id"] = station["site_id"] if station else ""
            row[f"{group}_source"] = station["main_source"] if station else ""
            row[f"{group}_source_station_id"] = station["source_station_id"] if station else ""
            row[f"{group}_valid_measured_dates"] = station["valid_measured_days"] if station else ""
            row[f"{prefix}_flow_obs_availability_start"] = station["start_date"] if station else ""
            row[f"{prefix}_flow_obs_availability_end"] = station["end_date"] if station else ""
            row[f"{prefix}_flow_obs_timezone"] = ""  # Requires reviewed provider/product evidence.
            choices = main_products.get((group, station["site_id"]), []) if station else []
            if station and not choices:
                raise ValueError(f"No main-source products: {group}/{station['site_id']}")
            selected = [p["product_id"] for p in choices if p["selected_by_user"].lower() == "true"]
            if len(selected) > 1:
                raise ValueError("Multiple explicit product choices for one station")
            row[f"{group}_main_product_ids"] = json.dumps([p["product_id"] for p in choices], ensure_ascii=False)
            row[f"{group}_selected_product_id"] = selected[0] if selected else ""
            row[f"{group}_coordinate_check_needed"] = station.get("coordinate_check_needed", "") if station else ""
            if not station:
                unavailable.append(dict(
                    Country=row["Country"], Station_id=oid,
                    Missing="dv" if group == "daily" else "iv",
                    Reason=f"No eligible {group} product in the curated catalogue",
                ))
        result.append(row)
    return result, unavailable, product_links


def write_csv(path, rows, fields=None):
    fields = fields or list(rows[0])
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def validate_output(release, output):
    """Reject destinations that could overwrite a source collection."""
    release, output = Path(release).resolve(), Path(output).resolve()
    if output == release or output.is_relative_to(release):
        raise ValueError("Metadata must be written outside the source release")
    from config import PROJECT_ROOT, RAW_ROOT, REPOSITORY_ROOT
    for source in [PROJECT_ROOT / "v4", PROJECT_ROOT / "v3", RAW_ROOT, REPOSITORY_ROOT]:
        if output == source or output.is_relative_to(source) or source.is_relative_to(output):
            raise ValueError(f"Metadata destination overlaps protected source: {output}")
    return release, output


def create_metadata(release, output, create_folders=False, overwrite=False):
    release, output = validate_output(release, output)
    names = ["camels_spat_metadata.csv", "camels_spat_unusable.csv", "discharge_products.csv", "discharge_metadata_provenance.json"]
    if not overwrite and any((output / name).exists() for name in names):
        raise FileExistsError("Metadata already exists; use --overwrite only when intentionally rebuilding it")
    metadata, unavailable, products = build_tables(release)
    inputs = [release / "delineation" / name for name in ["stations.csv", "station_crosswalk.csv"]]
    inputs += [release / g / name for g in ["daily", "subdaily"] for name in ["stations.csv", "products.csv"]]
    provenance = {
        "source_release": str(release),
        "inputs_sha256": {str(p.relative_to(release)): hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs},
        "outlets": len(metadata), "products": len(products),
        "missing_hourly_counts": "Not calculated before temporal standardization",
        "time_zones": "Not inferred from country or coordinates",
    }
    output.mkdir(parents=True, exist_ok=True)
    write_csv(output / names[0], metadata)
    write_csv(output / names[1], unavailable, ["Country", "Station_id", "Missing", "Reason"])
    write_csv(output / names[2], products)
    (output / names[3]).write_text(json.dumps(provenance, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    if create_folders:
        for row in metadata:
            (output / "basin_data" / row["site_id"] / "observations").mkdir(parents=True, exist_ok=True)
    return provenance


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release", type=Path, default=SETTINGS["release"])
    parser.add_argument("--output", type=Path, default=SETTINGS["metadata_root"])
    parser.add_argument("--create-folders", action="store_true")
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()
    print(json.dumps(create_metadata(args.release, args.output, args.create_folders, args.overwrite), indent=2))


if __name__ == "__main__":
    main()
