"""Active workflow helpers; see ../../README.md for the selection policy."""

from config import PACKAGE, SUPPORT, WORK, PROJECT_ROOT, RAW_ROOT


import json
from identify_station_duplicates import xy, distance


def coordinate_options(row):
    options = []
    if xy(row) is not None:
        options.append(
            dict(latitude=row["latitude"], longitude=row["longitude"], basis="primary")
        )
    for point in json.loads(row.get("coordinate_variants_json") or "[]"):
        item = dict(
            latitude=str(point[0]),
            longitude=str(point[1]),
            basis="source inventory alternative",
        )
        if xy(item) is not None and (not any((xy(v) == xy(item) for v in options))):
            options.append(item)
    return options


def distance_evidence(a, b):
    status = lambda r: (
        "Valid primary coordinates"
        if xy(r) is not None
        else (
            "Conflicting alternatives; no selected primary"
            if coordinate_options(r)
            else "Coordinates unavailable"
        )
    )
    (left, right) = (status(a), status(b))
    d = distance(a, b)
    alternatives = [
        distance(x, y) for x in coordinate_options(a) for y in coordinate_options(b)
    ]
    return dict(
        distance_km=d,
        distance_status=(
            "Calculated from both primary locations"
            if d is not None
            else "No unique primary distance"
        ),
        distance_missing_reason=(
            "" if d is not None else "Left: " + left + "; right: " + right
        ),
        left_coordinate_status=left,
        right_coordinate_status=right,
        alternative_distance_min_km=min(alternatives) if alternatives else "",
        alternative_distance_max_km=max(alternatives) if alternatives else "",
        alternative_distance_combinations=len(alternatives),
        alternative_distance_basis=(
            "Range across reported coordinate combinations; not a chosen station location"
            if alternatives and d is None
            else ""
        ),
    )
