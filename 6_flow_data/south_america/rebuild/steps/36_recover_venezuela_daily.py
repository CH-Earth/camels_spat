#!/usr/bin/env python3
"""Register the Venezuelan daily CSVs and assess recoverable source coordinates.

Recovery staging only: published v3 station tables and discharge products are
never changed. Reuses v3 availability functions and keeps every original ID.
Metadata files and their public HydroShare catalogues must be preserved under
inputs/venezuela_recovery/original_metadata before running this script.
"""

import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from config import PACKAGE, SUPPORT, WORK, PROJECT_ROOT, RAW_ROOT

from pathlib import Path
from collections import Counter, defaultdict
import csv, hashlib, json, math, re, sys, unicodedata
import numpy as np
import pandas as pd
import geopandas as gpd
from dga_quality import stats, historical

V3 = WORK
PROJECT = PROJECT_ROOT
RAW = RAW_ROOT / "HYDROSHARE_Venezuela"
ROOT = V3 / "inputs/venezuela_recovery"
META = ROOT / "original_metadata"
OUT = V3 / "audit/venezuela_recovery"
ORIGINAL = "https://www.hydroshare.org/resource/6d6104665e4842d4b58035066bb34fa0/"
NETWORK = "https://www.hydroshare.org/resource/c949a3dc4da44e42a09f768d370f33ef/"
WORLD = "https://www.hydroshare.org/resource/990a8fde65ab4d58955591c9ae37d06e/"
csv.field_size_limit(50_000_000)


def read(p):
    with p.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write(p, rows):
    fields = list(dict.fromkeys(k for r in rows for k in r))
    p.parent.mkdir(parents=True, exist_ok=True)
    with p.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def norm(s):
    s = unicodedata.normalize("NFKD", s.upper()).encode("ascii", "ignore").decode()
    s = re.sub(r"\bPTE\b", "PUENTE", s)
    s = re.sub(r"\bHDA\b", "HACIENDA", s)
    return re.sub("[^A-Z0-9]", "", s)


def packed(v):
    return json.dumps(v, ensure_ascii=False, separators=(",", ":"))


def jsonout(p, v):
    p.write_text(json.dumps(v, ensure_ascii=False, indent=2) + "\n")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    (ROOT / "date_masks").mkdir(exist_ok=True)
    originals = {
        r["file_name"]: r
        for f in ["files.json", "original_page2.json"]
        for r in json.loads((META / f).read_text())["results"]
    }
    assert len(originals) == 181
    world = {
        r["samplingFeatureCode"]: r
        for r in read(META / "station_metadata/World_Stations.csv")
        if r["state"] == "Venezuela"
    }
    assert len(world) == 250
    vector = gpd.read_file(META / "station_metadata/Venezuela_Stations.shp")
    assert str(vector.crs) == "EPSG:4326"
    shp = {str(r["ID_1"]): r for _, r in vector.iterrows()}
    assert len(shp) == 133
    result = []
    registry = []
    annual = []
    qc = Counter()
    metadata_manifest = []
    for path in sorted(META.rglob("*")):
        if path.is_file():
            metadata_manifest.append(
                dict(
                    path=str(path.relative_to(V3)),
                    bytes=path.stat().st_size,
                    sha256=sha(path),
                )
            )
    for path in sorted(RAW.glob("*.csv")):
        assert path.name in originals
        assert (
            hashlib.md5(path.read_bytes()).hexdigest()
            == originals[path.name]["checksum"]
        ), path
        code, name = path.stem.split("_", 1)
        key = "local_datasets|HYDROSHARE_Venezuela:station:" + code
        f = pd.read_csv(path, dtype=str, keep_default_na=False)
        assert list(f) == ["Datetime", "Streamflow (m3/s)"]
        t = pd.to_datetime(f.Datetime, format="mixed", errors="coerce")
        q = pd.to_numeric(f["Streamflow (m3/s)"], errors="coerce").to_numpy(float)
        good = (
            t.notna().to_numpy()
            & np.isfinite(q)
            & (q >= 0)
            & (t >= pd.Timestamp("1800-01-01")).to_numpy()
            & (t <= pd.Timestamp("2026-12-03")).to_numpy()
        )
        ts = t.to_numpy(dtype="datetime64[ns]").astype("int64")
        distinct = (
            pd.DataFrame(dict(time=ts[good], q=q[good])).groupby("time").q.nunique()
        )
        conflicts = distinct.index[distinct > 1].to_numpy()
        good &= ~np.isin(ts, conflicts)
        d = t.to_numpy(dtype="datetime64[D]")
        days = np.unique(d[good].astype("int32"))
        s = stats(days)
        h = (
            historical(days)
            if len(days) and not s["valid_measurement_days_from_1980"]
            else {}
        )
        modern = s["valid_measurement_days_from_1980"]
        available = modern >= 366 or (
            modern == 0 and h.get("historical_window_passes", False)
        )
        w = world.get(code)
        v = shp.get(code)
        coordinate_distance_km = ""
        coordinate_conflict = False
        coordinate = False
        basis = (
            "No matching original CSV identifier in the contributor station catalogue"
        )
        lat = lon = ""
        coord_file = ""
        footprint = False
        if v is not None and len(days):
            footprint = (
                str(pd.Timestamp(v["Initial_Da"]).date())
                == s["first_valid_observation"]
                and str(pd.Timestamp(v["Final_Date"]).date())
                == s["last_valid_observation"]
                and int(v["Total_Days"]) == int(good.sum())
                and np.isclose(
                    float(v["Min"]), float(q[good].min()), rtol=1e-7, atol=1e-9
                )
                and np.isclose(
                    float(v["Max"]), float(q[good].max()), rtol=1e-7, atol=1e-9
                )
                and np.isclose(
                    float(v["Mean"]), float(q[good].mean()), rtol=1e-7, atol=1e-9
                )
            )
        footprint = bool(footprint)
        if w:
            assert w["county"] == "INAMEH"
            exact = norm(name) == norm(w["name"])
            if exact or footprint:
                coordinate = True
                basis = (
                    "Exact CSV identifier and normalized station name in same-contributor metadata"
                    if exact
                    else "Exact CSV identifier plus matching source observation fingerprint (period, count, minimum, maximum and mean); filename spelling variant retained"
                )
                lat = float(v["Latitude"]) if v is not None else float(w["latitude"])
                lon = float(v["Longitude"]) if v is not None else float(w["longitude"])
                coord_file = (
                    "Venezuela_Stations.shp:Latitude/Longitude attributes"
                    if v is not None
                    else "World_Stations.csv:latitude/longitude attributes"
                )
                assert (
                    -90 <= lat <= 90
                    and -180 <= lon <= 180
                    and math.isfinite(lat)
                    and math.isfinite(lon)
                )
                if v is not None:
                    a, b = math.radians(lat), math.radians(float(w["latitude"]))
                    dl = math.radians(lon - float(w["longitude"]))
                    coordinate_distance_km = (
                        6371.0088
                        * 2
                        * math.asin(
                            min(
                                1,
                                math.sqrt(
                                    math.sin((a - b) / 2) ** 2
                                    + math.cos(a) * math.cos(b) * math.sin(dl / 2) ** 2
                                ),
                            )
                        )
                    )
                    coordinate_conflict = (
                        abs(lat - float(w["latitude"])) >= 0.00001
                        or abs(lon - float(w["longitude"])) >= 0.00001
                    )
                    if coordinate_conflict:
                        coordinate = False
                        lat = lon = ""
                        basis = "Matching station identity but inconsistent coordinates between contributor catalogues; both alternatives preserved for review"
            else:
                basis = "Matching CSV identifier but unresolved station-name difference"
        candidates = [
            z
            for z in world.values()
            if norm(z["name"]) == norm(name) and z["samplingFeatureCode"] != code
        ]
        # A different same-provider ID never supplies automatic coordinates.
        status = (
            "Review: conflicting coordinate catalogues"
            if coordinate_conflict
            else (
                "Keep candidate"
                if coordinate and available
                else (
                    "Exclude: missing coordinates"
                    if not coordinate
                    else "Exclude: insufficient daily availability"
                )
            )
        )
        job = dict(
            path=str(path.relative_to(RAW_ROOT)),
            product="INAMEH_HydroShare_archived_daily_discharge",
            grain="daily",
            date_column="Datetime",
            value_column="Streamflow (m3/s)",
            unit="m3/s",
            daily_mean_assumed=False,
            nonnegative_discharge_only=True,
            measurement_days=len(days),
            source_sha256=sha(path),
            assessment_cutoff="2026-12-03",
            source_url=ORIGINAL,
        )
        r = dict(
            source_station_key=key,
            station_id=key.split("|", 1)[1],
            station_code=code,
            station_name=name.replace("_", " "),
            country="Venezuela",
            source="HYDROSHARE_Venezuela",
            original_data_provider="INAMEH, as identified by the original HydroShare resource",
            timestep="daily",
            source_csv=os.path.relpath(path, PROJECT),
            source_csv_sha256=sha(path),
            source_csv_matches_original_HydroShare_checksum=True,
            registered_daily_series=True,
            latitude=lat,
            longitude=lon,
            coordinates_recovered=coordinate,
            coordinate_catalogue_conflict=coordinate_conflict,
            coordinate_catalogue_distance_km=coordinate_distance_km,
            network_latitude=float(v["Latitude"]) if v is not None else "",
            network_longitude=float(v["Longitude"]) if v is not None else "",
            world_latitude=w["latitude"] if w else "",
            world_longitude=w["longitude"] if w else "",
            coordinate_match_basis=basis,
            coordinate_metadata_file=coord_file,
            coordinate_metadata_url=NETWORK if v is not None else WORLD if w else "",
            coordinate_datum="WGS84 / EPSG:4326" if coordinate else "",
            coordinate_origin=(
                "Published same-contributor station metadata; not independently verified against an official INAMEH station catalogue"
                if coordinate
                else ""
            ),
            station_name_in_coordinate_metadata=w["name"] if w else "",
            source_observation_fingerprint_matches_shapefile=footprint,
            catalogue_Q_flag=w["Q"] if w else "",
            drainage_area_km2="",
            model_area_not_used_as_reported_drainage_area=True,
            source_identifier_type="Original HydroShare CSV station identifier; equivalence to official INAMEH coding not independently established",
            coordinate_review_required=bool(coordinate or coordinate_conflict),
            name_only_other_ID_candidates_json=packed(
                [
                    dict(
                        station_code=z["samplingFeatureCode"],
                        name=z["name"],
                        latitude=z["latitude"],
                        longitude=z["longitude"],
                        reason="Different same-provider ID; not applied automatically",
                    )
                    for z in candidates
                ]
            ),
            source_rows=len(f),
            finite_numeric_rows=int(np.isfinite(q).sum()),
            negative_rows=int((np.isfinite(q) & (q < 0)).sum()),
            conflicting_timestamps=len(conflicts),
            availability_passes_without_coordinate_requirement=bool(available),
            selection_result=status,
            **s,
            **h,
            series_definitions_json=packed([job]),
        )
        result.append(r)
        registry.append(
            dict(
                source_station_key=key,
                station_id=r["station_id"],
                source=r["source"],
                country="Venezuela",
                station_code=code,
                station_name=r["station_name"],
                latitude=lat,
                longitude=lon,
                original_data_provider=r["original_data_provider"],
                series_definitions_json=packed([job]),
                metadata_recovery=r,
            )
        )
        np.savez_compressed(
            ROOT / "date_masks" / f"{code}.npz",
            daily=days,
            subdaily=np.array([], dtype="int32"),
            occasional=np.array([], dtype="int32"),
        )
        years, counts = np.unique(
            days.astype("datetime64[D]").astype("datetime64[Y]").astype(int) + 1970,
            return_counts=True,
        )
        annual.extend(
            dict(source_station_key=key, year=int(y), valid_measured_days=int(n))
            for y, n in zip(years, counts)
        )
        qc.update(
            source_rows=len(f),
            negative_rows=r["negative_rows"],
            conflicting_timestamps=len(conflicts),
        )
    assert len(result) == 181 and len({r["station_code"] for r in result}) == 181
    write(OUT / "station_availability_and_coordinates.csv", result)
    write(ROOT / "annual_valid_measured_days.csv", annual)
    write(
        ROOT / "daily_series_registry.csv",
        [
            {
                k: packed(val) if k == "metadata_recovery" else val
                for k, val in r.items()
            }
            for r in registry
        ],
    )
    jsonout(ROOT / "daily_series_registry.json", registry)
    jsonout(
        ROOT / "metadata_input_manifest.json",
        dict(
            original_resource=ORIGINAL,
            station_network=NETWORK,
            world_station_catalogue=WORLD,
            files=metadata_manifest,
        ),
    )
    summary = dict(
        assessment_date="2026-12-03",
        source_csvs_registered=len(result),
        local_CSV_bytes_match_original_resource=181,
        station_identifier_matches=sum(
            bool(world.get(r["station_code"])) for r in result
        ),
        coordinate_catalogue_conflicts=sum(
            r["coordinate_catalogue_conflict"] for r in result
        ),
        coordinate_recovered=sum(r["coordinates_recovered"] for r in result),
        coordinates_missing=sum(
            not r["coordinates_recovered"] and not r["coordinate_catalogue_conflict"]
            for r in result
        ),
        daily_availability_passes=sum(
            r["availability_passes_without_coordinate_requirement"] for r in result
        ),
        coordinate_and_availability_passes=sum(
            r["selection_result"] == "Keep candidate" for r in result
        ),
        outcomes=dict(Counter(r["selection_result"] for r in result)),
        all_IDs_preserved=True,
        same_provider_different_ID_name_candidates_not_applied=True,
        coordinates_from_CAMELS_GRDC_or_geocoding=False,
        modeled_drainage_areas_used=False,
        published_v3_station_tables_or_timeseries_modified=False,
        deduplication_or_final_publication_performed=False,
        quality_counts=dict(qc),
    )
    jsonout(OUT / "summary.json", summary)
    (OUT / "README.md").write_text(
        "# Recuperação das séries diárias da Venezuela\n\nOs 181 CSVs estão registrados e avaliados nesta etapa, com seus códigos e bytes originais preservados. A tabela station_availability_and_coordinates.csv contém disponibilidade real, coordenadas recuperadas, fontes e candidatos não aplicados. Os registros estão em ../../inputs/venezuela_recovery/daily_series_registry.csv e .json; as máscaras de datas e a contagem anual estão junto ao registro.\n\nDivergências entre os dois catálogos ficam sem coordenada principal: as duas alternativas e sua distância são preservadas para revisão.\n\nAs coordenadas vêm de catálogos publicados pelo mesmo colaborador do HydroShare, associados a INAMEH. Não foram verificadas diretamente contra um inventário oficial do INAMEH. Usam campos explícitos de latitude/longitude; COMID, geometria de rios e áreas simuladas não fornecem coordenadas ou áreas reportadas de bacias. Diferenças de grafia só são resolvidas com o mesmo ID e comprovação pelo período/contagem/estatísticas das observações. Outro ID do mesmo provedor não fornece automaticamente coordenadas.\n\nEsta etapa avalia a recuperação antes da deduplicação e não modifica sozinha as listas publicadas. A incorporação à v3 é realizada pelos scripts 37 e 38; consulte integration_validation.json e added_or_absorbed_stations.csv nesta pasta para o resultado publicado.\n"
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2), flush=True)


if __name__ == "__main__":
    main()
