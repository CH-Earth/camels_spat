"""Active workflow helpers; see ../../README.md for the selection policy."""

from config import PACKAGE, SUPPORT, WORK, PROJECT_ROOT, RAW_ROOT


import json, math
from remove_confirmed_duplicates import winner_key


def valid(latitude, longitude):
    try:
        return (
            latitude not in ["", None]
            and longitude not in ["", None]
            and math.isfinite(float(latitude))
            and math.isfinite(float(longitude))
            and (abs(float(latitude)) <= 90)
            and (abs(float(longitude)) <= 180)
        )
    except (ValueError, TypeError):
        return False


def preferred_main(records):
    best = min(records, key=winner_key)
    by_source = {r["source"]: r for r in records}
    if best["source"] not in {"CR2", "DGA"} or not {"CR2", "DGA"} <= by_source.keys():
        return best
    (cr2, dga) = (by_source["CR2"], by_source["DGA"])
    (nc, nd) = (int(cr2["valid_measurement_days"]), int(dga["valid_measurement_days"]))
    if nd > nc:
        return dga
    if (
        nc == nd
        and cr2["first_valid_observation"] == dga["first_valid_observation"]
        and (cr2["last_valid_observation"] == dga["last_valid_observation"])
    ):
        return cr2
    return best


def preference_audit(stations, previous):
    audit = []
    for row in stations:
        records = [json.loads(row["main_metadata_json"])] + json.loads(
            row["absorbed_station_metadata_json"]
        )
        by_source = {r["source"]: r for r in records}
        if not {"CR2", "DGA"} <= by_source.keys():
            continue
        (cr2, dga) = (by_source["CR2"], by_source["DGA"])
        (nc, nd) = (
            int(cr2["valid_measurement_days"]),
            int(dga["valid_measurement_days"]),
        )
        same_period = (
            cr2["first_valid_observation"] == dga["first_valid_observation"]
            and cr2["last_valid_observation"] == dga["last_valid_observation"]
        )
        reason = (
            "DGA has more valid measured dates"
            if nd > nc
            else (
                "CR2 has more valid measured dates"
                if nc > nd
                else (
                    "Equal data and same record period: prefer CR2"
                    if same_period
                    else "Equal data, different periods: existing date tie-break applies"
                )
            )
        )
        chosen = preferred_main([cr2, dga])
        audit.append(
            dict(
                candidate_id=row["candidate_id"],
                station_name=row["station_name"],
                cr2_source_station_key=cr2["source_station_key"],
                dga_source_station_key=dga["source_station_key"],
                cr2_valid_measurement_days=nc,
                dga_valid_measurement_days=nd,
                cr2_first_valid_observation=cr2["first_valid_observation"],
                cr2_last_valid_observation=cr2["last_valid_observation"],
                dga_first_valid_observation=dga["first_valid_observation"],
                dga_last_valid_observation=dga["last_valid_observation"],
                same_record_period=same_period,
                preferred_cr2_dga_source=chosen["source"],
                preference_reason=reason,
                current_main_source=row["main_source"],
                current_main_source_station_key=row["main_source_station_key"],
                previous_main_source_station_key=previous.get(
                    row["candidate_id"], row["main_source_station_key"]
                ),
                main_source_changed=previous.get(
                    row["candidate_id"], row["main_source_station_key"]
                )
                != row["main_source_station_key"],
                manual_choice_preserved=bool(row["review_selected_source_key"]),
            )
        )
    return audit
