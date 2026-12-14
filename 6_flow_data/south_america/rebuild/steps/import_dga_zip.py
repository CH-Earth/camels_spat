#!/usr/bin/env python3
"""Stream the user-supplied DGA native-Q ZIP without extracting its 4.2 GB CSVs.

Partition records by official eight-digit base code, retaining the published
check-digit code and archive/member/row provenance. Levels are retained as
source context, never interpreted as discharge. Raw inputs are read only.
"""

import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from config import PACKAGE, SUPPORT, WORK, PROJECT_ROOT, RAW_ROOT

from pathlib import Path
from collections import Counter
import argparse, csv, gzip, hashlib, json, re, zipfile
import numpy as np
import pandas as pd

RELEASE = WORK
PROJECT = PROJECT_ROOT
ZIP = RAW_ROOT / "DGA/AM006T0027344.zip"
OUT = RELEASE / "inputs/dga_subdaily_zip"
PARTS = RELEASE / "work/dga_zip_partitions"


SOURCE_DIR = RAW_ROOT / "DGA/streamflow/subdaily/AM006T0027344"
ARCHIVE_ID = json.loads((SUPPORT / "dga_archive_identity.json").read_text())


def archive_hash():
    return digest(ZIP) if ZIP.is_file() else ARCHIVE_ID["source_zip_sha256"]


def archive_size():
    return ZIP.stat().st_size if ZIP.is_file() else ARCHIVE_ID["source_zip_bytes"]


class OriginalArchive:
    def __enter__(self):
        if ZIP.is_file():
            self.zip = zipfile.ZipFile(ZIP)
            return self.zip
        import types, zlib

        self.zip = None
        self.paths = {}
        self.members = []
        files = {p.name: p for p in SOURCE_DIR.rglob("*.csv")}
        entries = json.loads((SUPPORT / "dga_zip_members.json").read_text())
        assert len(files) == len(entries)
        for entry in entries:
            path = files[Path(entry["name"]).name]
            crc = 0
            with path.open("rb") as f:
                for block in iter(lambda: f.read(4 * 1024 * 1024), b""):
                    crc = zlib.crc32(block, crc)
            assert (
                path.stat().st_size == entry["uncompressed_bytes"]
                and f"{crc:08x}" == entry["crc32"]
            ), path
            self.paths[entry["name"]] = path
            self.members.append(
                types.SimpleNamespace(
                    filename=entry["name"],
                    file_size=path.stat().st_size,
                    CRC=crc,
                    is_dir=lambda: False,
                )
            )
        print(
            "Verified every extracted CSV against original archive member sizes and CRC32 checksums.",
            flush=True,
        )
        return self

    def infolist(self):
        return self.members

    def open(self, info):
        return self.paths[info.filename].open("rb")

    def __exit__(self, *args):
        if self.zip:
            self.zip.close()


def savejson(p, value):
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n")


def digest(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def partition():
    OUT.mkdir(parents=True, exist_ok=True)
    PARTS.mkdir(parents=True, exist_ok=True)
    if (OUT / "partition_complete.json").exists():
        previous = json.loads((OUT / "partition_complete.json").read_text())
        assert archive_size() == previous["source_zip_bytes"]
        assert (
            archive_hash() == previous["source_zip_sha256"]
        ), "DGA ZIP changed: use a new import workspace"
        print(
            "Verified unchanged ZIP; completed station partition retained.", flush=True
        )
        return
    assert not list(
        PARTS.glob("*.csv.gz")
    ), "Incomplete partition: remove only generated partition files before restarting"
    members = []
    counts = Counter()
    bad_codes = Counter()
    total = 0
    with OriginalArchive() as z:
        names = [
            i
            for i in z.infolist()
            if not i.is_dir() and i.filename.lower().endswith(".csv")
        ]
        for member_id, info in enumerate(names):
            offset = 0
            with z.open(info) as stream:
                for frame in pd.read_csv(
                    stream, dtype=str, keep_default_na=False, chunksize=250000
                ):
                    assert list(frame) == [
                        "codest",
                        "fecmed",
                        "nivel",
                        "caudal",
                    ], info.filename
                    raw = frame.codest.str.strip()
                    parsed = raw.str.extract(r"^(\d{1,8})(?:-([0-9Kk]))?$")
                    good = parsed[0].notna()
                    bad_codes.update(raw[~good])
                    frame["source_row"] = np.arange(offset + 1, offset + len(frame) + 1)
                    offset += len(frame)
                    total += len(frame)
                    frame = frame.loc[good].copy()
                    frame["station_code"] = parsed.loc[good, 0].str.zfill(8)
                    frame["codest"] = raw.loc[good]
                    frame["source_member_id"] = member_id
                    for code, part in frame.groupby("station_code", sort=False):
                        path = PARTS / (code + ".csv.gz")
                        part[
                            [
                                "codest",
                                "fecmed",
                                "nivel",
                                "caudal",
                                "source_member_id",
                                "source_row",
                            ]
                        ].to_csv(
                            path,
                            mode="at",
                            header=not path.exists(),
                            index=False,
                            compression={"method": "gzip", "compresslevel": 1},
                        )
                        counts[code] += len(part)
            members.append(
                dict(
                    member_id=member_id,
                    name=info.filename,
                    rows=offset,
                    uncompressed_bytes=info.file_size,
                    crc32=f"{info.CRC:08x}",
                    crc_checked_on_full_read=True,
                )
            )
            if member_id % 5 == 0 or member_id + 1 == len(names):
                progress = dict(
                    members_completed=member_id + 1,
                    members_total=len(names),
                    rows_read=total,
                    station_codes=len(counts),
                )
                print(progress, flush=True)
                savejson(OUT / "import_progress.json", progress)
    savejson(OUT / "zip_members.json", members)
    savejson(
        OUT / "partition_complete.json",
        dict(
            passed=True,
            source_zip=os.path.relpath(ZIP, PROJECT),
            source_zip_bytes=archive_size(),
            input_form=(
                "original_zip"
                if ZIP.is_file()
                else "original_extracted_members_crc32_verified"
            ),
            source_zip_sha256=archive_hash(),
            members=len(members),
            rows_read=total,
            station_rows=dict(sorted(counts.items())),
            invalid_station_codes=dict(bad_codes),
            no_full_archive_extraction=True,
            raw_zip_unchanged=True,
        ),
    )
    print(
        "DGA station partition completed",
        len(counts),
        "stations",
        total,
        "rows",
        flush=True,
    )


def normalize():
    from dga_quality import classify_days, stats

    report = json.loads((OUT / "partition_complete.json").read_text())
    target = OUT / "streamflow"
    target.mkdir(exist_ok=True)
    summary = []
    complete = OUT / "station_assessment.csv"
    old = {}
    if complete.exists():
        with complete.open() as f:
            old = {r["station_code"]: r for r in csv.DictReader(f)}
    total = len(report["station_rows"])
    for i, code in enumerate(report["station_rows"], 1):
        meta = OUT / "station_metadata" / (code + ".json")
        if meta.exists() and (target / (code + ".csv.gz")).exists():
            item = json.loads(meta.read_text())
            assert digest(target / (code + ".csv.gz")) == item["product_sha256"]
            assert digest(PROJECT / item["date_mask_path"]) == item["date_mask_sha256"]
            summary.append(item)
            continue
        p = PARTS / (code + ".csv.gz")
        frame = pd.read_csv(p, dtype=str, keep_default_na=False)
        stamps = pd.to_datetime(frame.fecmed, format="mixed", errors="coerce")
        q = pd.to_numeric(frame.caudal, errors="coerce").to_numpy(float)
        d = stamps.to_numpy(dtype="datetime64[D]")
        s = stamps.to_numpy(dtype="datetime64[ns]").astype("int64")
        dated = ~np.isnat(d)
        valid_date = (
            dated
            & (d >= np.datetime64("1800-01-01"))
            & (d <= np.datetime64("2026-12-01"))
        )
        finite = np.isfinite(q)
        nonnegative = finite & (q >= 0)
        candidate = valid_date & nonnegative
        # Conflicting finite nonnegative Q at one exact source timestamp is not
        # resolved by archive order. All original rows remain traceable.
        values = pd.DataFrame({"time": s[candidate], "q": q[candidate]})
        nvalues = values.groupby("time").q.nunique()
        conflicting = np.isin(s, nvalues.index[nvalues > 1].to_numpy())
        equivalent = (
            pd.DataFrame({"time": s, "q": q}).duplicated(["time", "q"]).to_numpy()
            & candidate
            & ~conflicting
        )
        good = candidate & ~conflicting & ~equivalent
        unique_stamps = np.unique(s[good])
        groups = classify_days(unique_stamps)
        days = groups["subdaily"]
        scope = valid_date & np.isin(d.astype("int32"), days)
        quality = np.full(len(frame), "missing_or_nonnumeric_q", dtype=object)
        quality[finite & (q < 0)] = "negative_or_missing_sentinel_q"
        quality[~valid_date] = "invalid_or_out_of_assessment_date"
        quality[conflicting] = "conflicting_q_at_same_timestamp"
        quality[equivalent] = "repeated_identical_discharge_timestamp"
        quality[good] = "eligible_numeric_observation"
        quality[good & ~scope] = "daily_or_occasional_cadence_outside_subdaily_scope"
        eligible = good & scope
        # Preserve raw strings and level in separate columns; the active Q
        # column masks unresolvable values rather than inventing a preferred Q.
        normalized = pd.DataFrame(
            dict(
                timestamp=frame.fecmed,
                discharge_m3_s=np.where(eligible, q, np.nan),
                source_value=frame.caudal,
                source_level=frame.nivel,
                source_station_code=frame.codest,
                source_member_id=frame.source_member_id,
                source_row=frame.source_row,
                quality_flag=quality,
                is_valid_numeric_q=eligible,
                source_cadence_scope=np.where(scope, "subdaily", "outside_subdaily"),
            )
        )
        normalized.to_csv(
            target / (code + ".csv.gz"),
            index=False,
            compression={"method": "gzip", "compresslevel": 3},
        )
        cache = OUT / "date_masks" / (code + ".npz")
        cache.parent.mkdir(exist_ok=True)
        np.savez_compressed(cache, **groups)
        intervals = (
            np.diff(unique_stamps) / 60_000_000_000
            if len(unique_stamps) > 1
            else np.array([])
        )
        short = intervals[(intervals > 0) & (intervals <= 1440)]
        intervals_values, interval_counts = np.unique(
            np.round(short, 6), return_counts=True
        )
        ranked = np.argsort(interval_counts)[::-1][:8]
        item = dict(
            station_code=code,
            source_rows=len(frame),
            numeric_value_rows=int(finite.sum()),
            missing_or_nonnumeric_rows=int((~finite).sum()),
            negative_value_rows=int((finite & (q < 0)).sum()),
            invalid_date_rows=int((~dated).sum()),
            out_of_assessment_date_rows=int((dated & ~valid_date).sum()),
            conflicting_timestamp_rows=int(conflicting.sum()),
            conflicting_timestamps=int((nvalues > 1).sum()),
            repeated_identical_discharge_rows=int(equivalent.sum()),
            zero_value_rows=int((eligible & (q == 0)).sum()),
            eligible_subdaily_observations=int(eligible.sum()),
            daily_cadence_dates=len(groups["daily"]),
            occasional_cadence_dates=len(groups["occasional"]),
            source_members=";".join(
                map(str, sorted(set(frame.source_member_id.astype(int))))
            ),
            original_codes_json=json.dumps(sorted(set(frame.codest))),
            observed_short_interval_minutes_json=json.dumps(
                {str(intervals_values[k]): int(interval_counts[k]) for k in ranked}
            ),
            product_path=os.path.relpath(target / (code + ".csv.gz"), PROJECT),
            product_sha256=digest(target / (code + ".csv.gz")),
            date_mask_path=os.path.relpath(cache, PROJECT),
            date_mask_sha256=digest(cache),
            **stats(days),
        )
        savejson(meta, item)
        summary.append(item)
        p.unlink()
        if i % 25 == 0 or i == total:
            print("Assessed native DGA stations", i, "/", total, flush=True)
    complete.parent.mkdir(parents=True, exist_ok=True)
    fields = list(dict.fromkeys(k for r in summary for k in r))
    with complete.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(summary)
    print(
        "DGA observation normalization completed", len(summary), "stations", flush=True
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=["partition", "normalize"])
    a = p.parse_args()
    (partition if a.stage == "partition" else normalize)()
