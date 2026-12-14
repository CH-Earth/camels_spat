"""Active workflow helpers; see ../../README.md for the selection policy."""

from config import PACKAGE, SUPPORT, WORK, PROJECT_ROOT, RAW_ROOT


from collections import defaultdict
from itertools import combinations
from decimal import Decimal, InvalidOperation
from difflib import SequenceMatcher
import csv, json, math, re, unicodedata

SIMILARITY_THRESHOLD = 0.9


def read(p):
    with p.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def code(v):
    v = str(v).upper().strip().removeprefix("PE_")
    if re.fullmatch("\\d+\\.0", v):
        v = v[:-2]
    return v.lstrip("0") or "0" if v.isdigit() else v


def exact_name(v):
    return str(v).strip().casefold()


def similar_name(v):
    v = unicodedata.normalize("NFKD", str(v).casefold())
    v = "".join((c for c in v if not unicodedata.combining(c)))
    return " ".join("".join((c if c.isalnum() else " " for c in v)).split())


def name_score(a, b):
    (a, b) = (similar_name(a), similar_name(b))
    if not a or not b:
        return 0.0
    return min(
        SequenceMatcher(None, a, b, autojunk=False).ratio(),
        SequenceMatcher(None, b, a, autojunk=False).ratio(),
    )


def xy(r):
    try:
        (lat, lon) = (Decimal(r["latitude"]), Decimal(r["longitude"]))
        return (
            (lat, lon)
            if lat.is_finite()
            and lon.is_finite()
            and (-90 <= lat <= 90)
            and (-180 <= lon <= 180)
            else None
        )
    except (InvalidOperation, ValueError, TypeError, KeyError):
        return None


def distance(a, b):
    (aa, bb) = (xy(a), xy(b))
    if aa is None or bb is None:
        return None
    (lat1, lon1, lat2, lon2) = map(math.radians, map(float, [*aa, *bb]))
    h = (
        math.sin((lat2 - lat1) / 2) ** 2
        + math.cos(lat1) * math.cos(lat2) * math.sin((lon2 - lon1) / 2) ** 2
    )
    return 12742 * math.asin(min(1, math.sqrt(h)))


class Groups:

    def __init__(self, parents):
        self.parent = {k: k for k in parents}
        self.members = {k: {k} for k in parents}

    def find(self, k):
        while self.parent[k] != k:
            self.parent[k] = self.parent[self.parent[k]]
            k = self.parent[k]
        return k

    def link(self, a, b):
        (a, b) = (self.find(a), self.find(b))
        if a == b:
            return True
        if a > b:
            (a, b) = (b, a)
        self.parent[b] = a
        self.members[a] |= self.members.pop(b)
        return True


def official_tokens(row, ina, snih):
    src = row["source"]
    c = code(row["national_station_code"] or row["station_code"])
    values = []
    if row["station_code"]:
        values.append(
            (
                row["country"] + "|PROVIDER_" + src,
                (row.get("ana_catalogue_id") or row["station_code"]).strip(),
                (
                    "ANA catalogue ID"
                    if src == "ANA_PERU" and row.get("ana_catalogue_id")
                    else "Exact provider station code"
                ),
            )
        )
    if src in {"DGA", "CR2", "CAMELS-CL"}:
        values.append(
            ("CL_DGA", c, "Shared DGA national station ID, numeric padding normalized")
        )
    elif src in {"HIDROWEB", "CAMELS-BR"}:
        values.append(("BR_ANA", c, "Shared ANA Hidroweb national station ID"))
    elif src == "ONS":
        parts = row["station_code"].strip().upper().split("_")
        if len(parts) == 2 and parts[0] == "F" and parts[1].isdigit():
            values.append(
                (
                    "BR_ANA",
                    code(parts[1]),
                    "ONS F_numeric code split at underscore; numeric section is the ANA station ID",
                )
            )
    elif src == "ORE_HYBAM" and row["country"] == "Brazil":
        values.append(("BR_ANA", c, "Brazilian HYBAM ANA station ID"))
    elif src in {"IDEAM", "CAMELS-COL"}:
        values.append(("CO_IDEAM", c, "Shared IDEAM national station ID"))
    elif src in {"SENAMHI_PERU", "CAMELS-PE"}:
        values.append(("PE_SENAMHI", c, "Shared SENAMHI national station ID"))
    elif src == "ANA_PERU":
        providers = __import__("json").loads(
            row.get("ana_original_providers_json") or "[]"
        )
        if "SENAMHI" in providers:
            aliases = __import__("json").loads(
                row.get("ana_station_code_aliases_json") or "[]"
            )
            for v in aliases:
                if v not in {"", "0", "-"}:
                    values.append(
                        (
                            "PE_SENAMHI",
                            code(v),
                            "Published ANA/SNIRH station-code alias for an explicitly SENAMHI-supplied discharge configuration",
                        )
                    )
    elif src == "INA":
        m = ina.get(row["station_code"], {})
        if m.get("network_code") == "alturas_bdhi" and m.get("external_station_id"):
            values.append(
                (
                    "AR_RHN",
                    code(m["external_station_id"]),
                    "INA alturas_bdhi external ID in national RHN network",
                )
            )
    elif src == "SNIH":
        m = snih.get(row["station_code"], {})
        if m.get("network_code") == "1":
            values.append(
                (
                    "AR_RHN",
                    code(m["station_display_code"]),
                    "SNIH RHN official display ID within national network 1",
                )
            )
    elif src == "GRDC" and row["country"] == "Colombia":
        for value in re.findall("\\[([^]]+)\\]", row["station_name"]):
            if value.isdigit() and len(value) >= 7:
                values.append(
                    (
                        "CO_IDEAM",
                        code(value),
                        "IDEAM national ID explicitly embedded in GRDC station name",
                    )
                )
    return [(ns, identifier, basis) for (ns, identifier, basis) in values if identifier]


def find_matches(parents, ina, snih):
    """Propose pairs only; no distance or automatic-merge rule is applied here.

    Any shared official identifier, case-insensitive name or exact coordinate can
    seed a comparison. The active 20-km / 10-km / KGE policy is applied once, in
    deduplicate_filtered_stations.pair_metadata and qualify_pair. This avoids
    confusing an initial proposal with a confirmed identity.
    """
    identifiers = defaultdict(list)
    names = defaultdict(list)
    coordinates = defaultdict(list)
    for key, row in parents.items():
        for namespace, identifier, basis in official_tokens(row, ina, snih):
            identifiers[namespace, identifier].append(key)
        name = exact_name(row["station_name"])
        if name:
            names[name].append(key)
        point = xy(row)
        if point is not None:
            coordinates[point].append(key)
    pairs = set()
    for buckets in [identifiers, names, coordinates]:
        for members in buckets.values():
            for left, right in combinations(members, 2):
                pairs.add(tuple(sorted((left, right))))
    return ([dict(left=left, right=right) for left, right in sorted(pairs)], [])
