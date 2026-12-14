"""Select INA products without altering raw observations or their definitions."""

from config import PACKAGE, SUPPORT, WORK, PROJECT_ROOT, RAW_ROOT


import re

VERSION = "ina_daily_means_latest_native_v1"


def descriptor(product):
    definition = product["definition"]
    name = definition["product"]
    match = re.match(r"var_(\d+)_proc_(\d+)_series_(\d+)", name)
    if not match:
        return None, None, ""
    stamp = name.split(":snapshot_", 1)[1] if ":snapshot_" in name else ""
    return int(match[1]), match.group(0), stamp


def select(products, group):
    """One newest nonempty version per published INA product, separately by grain."""
    candidates = {}
    for i, product in enumerate(products):
        variable, identity, stamp = descriptor(product)
        if not product["group_valid_days"].get(group, 0):
            continue
        if group == "daily" and variable != 40:
            continue
        if group == "subdaily" and variable not in {4, 87}:
            continue
        if group == "occasional":
            continue  # Occasional coverage is retained separately from this selection.
        candidate = (stamp, product["definition"]["path"], i)
        if identity not in candidates or candidate > candidates[identity]:
            candidates[identity] = candidate
    return {item[2] for item in candidates.values()}
