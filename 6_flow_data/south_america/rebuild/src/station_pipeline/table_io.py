"""CSV export that preserves original codes, Unicode, nested JSON and precision."""

from config import PACKAGE, SUPPORT, WORK, PROJECT_ROOT, RAW_ROOT


from pathlib import Path
import csv
import json
import os
from workflow_paths import table_path

csv.field_size_limit(50000000)


def save_verified_csv(path, rows):
    """Write atomically, then check every saved field against the original value."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = list(dict.fromkeys((key for row in rows for key in row))) or ["status"]
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    with temporary.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        count = 0
        for actual, expected in zip(reader, rows, strict=True):
            for field in fields:
                value = expected.get(field, "")
                assert actual[field] == ("" if value is None else str(value)), (
                    path.name,
                    field,
                )
            count += 1
        assert count == len(rows)
    os.replace(temporary, path)
    return fields


def export_jsonl_tables(folder, names):
    """Read the assessment intermediate without coercing identifiers to numbers."""
    folder = Path(folder)
    for name in names:
        with (folder / "support" / (name + ".jsonl")).open(encoding="utf-8") as stream:
            headers = json.loads(next(stream))
            rows = [
                dict(zip(headers, json.loads(line), strict=True)) for line in stream
            ]
        save_verified_csv(table_path(folder, name), rows)
