"""Explicit product-level scope; reservoir influence does not exclude a gauge."""

from config import PACKAGE, SUPPORT, WORK, PROJECT_ROOT, RAW_ROOT


import json
from workflow_paths import BASE

POLICY = json.loads((BASE / "inputs/source_product_policy.json").read_text())
ALLOWED_ONS = {
    (p["family"], p["value_column"]) for p in POLICY["ONS"]["allowed_products"]
}


def allowed_ons_product(job):
    return (job["product"].split(":")[0], job["value_column"]) in ALLOWED_ONS


def boundary_checks():
    assert allowed_ons_product(
        dict(product="fluviometric_daily:val_vazaomedia", value_column="val_vazaomedia")
    )
    assert allowed_ons_product(
        dict(
            product="reservoir_daily:val_vazaonatural", value_column="val_vazaonatural"
        )
    )
    for family, column in [
        ("fluviometric_daily", "val_vazaomediaincr"),
        ("reservoir_daily", "val_vazaodefluente"),
        ("reservoir_daily", "val_vazaoafluente"),
        ("reservoir_hourly", "val_vazaoturbinada"),
        ("reservoir_hourly", "val_vazaovertida"),
        ("reservoir_hourly", "val_vazaomedia"),
    ]:
        assert not allowed_ons_product(
            dict(product=family + ":" + column, value_column=column)
        )


if __name__ == "__main__":
    boundary_checks()
    print(
        "Passed ordinary-flow, naturalized-flow and operational/component-flow boundaries."
    )
