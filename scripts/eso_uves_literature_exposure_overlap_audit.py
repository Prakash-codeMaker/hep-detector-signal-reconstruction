#!/usr/bin/env python3
"""Audit overlap between SQUAD coadd exposures and published H2 datasets."""
from __future__ import annotations

import csv
import json
import math
import re
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from astropy.io import fits

ROOT = Path.cwd()
FITS_PATH = ROOT / "weighted_coadd_run" / "reproduced.fits"
OUT = ROOT / "literature_exposure_overlap_audit"
TOLERANCE_SECONDS = 0.02

# Rahmani et al. (2013), MNRAS 435, 861-878, Table 1 (UTC start times).
RAHMANI_2013_TIMES = [
    "2010-07-13T07:59:03.56", "2010-07-15T07:46:52.45",
    "2010-08-09T06:33:45.04", "2010-08-10T07:06:48.37",
    "2010-08-19T07:45:02.18", "2010-10-05T01:22:39.57",
    "2011-10-31T02:30:27.36", "2011-10-31T04:20:34.65",
    "2011-11-01T02:10:20.43", "2011-11-02T01:57:51.97",
    "2011-11-03T02:03:07.21", "2011-11-04T00:36:35.75",
    "2011-11-04T02:33:35.34", "2012-07-16T08:19:06.35",
    "2012-07-25T07:34:12.34", "2012-08-14T06:22:02.87",
    "2012-08-16T05:57:14.67", "2012-08-16T07:54:15.53",
    "2012-08-22T07:37:54.22",
]
NOTERDAEME_2007_PROGRAMMES = {"072.A-0442", "073.A-0071", "074.A-0201"}
RAHMANI_2013_PROGRAMME = "185.A-0745"
TS_RE = re.compile(r"(20\d{2}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}(?:\.\d+)?)")


def decode(value: Any) -> str:
    if isinstance(value, bytes):
        return value.decode("ascii", "replace").strip()
    if hasattr(value, "item"):
        try:
            value = value.item()
        except Exception:
            pass
    if isinstance(value, bytes):
        return value.decode("ascii", "replace").strip()
    return str(value).strip()


def finite_float(value: Any) -> float | None:
    try:
        if value is None:
            return None
        result = float(value)
        return result if math.isfinite(result) else None
    except (TypeError, ValueError):
        return None


def parse_time(value: str) -> datetime | None:
    match = TS_RE.search(value)
    if not match:
        return None
    try:
        return datetime.fromisoformat(match.group(1)).replace(tzinfo=timezone.utc)
    except ValueError:
        return None


def programme_root(value: str) -> str:
    return re.sub(r"\s*\([^)]*\)\s*$", "", value).strip()


def load_exposures(path: Path) -> list[dict[str, Any]]:
    if not path.exists():
        raise FileNotFoundError(f"Missing reproduced coadd FITS: {path}")
    with fits.open(path, memmap=False) as hdul:
        hdu = next((h for h in hdul if h.name.upper() == "EXPOSUREINFO"), None)
        if hdu is None or hdu.data is None:
            raise RuntimeError("FITS has no populated ExposureInfo HDU")
        lookup = {name.upper(): name for name in (hdu.data.dtype.names or [])}

        def field(row, *names, default=""):
            for candidate in names:
                real_name = lookup.get(candidate.upper())
                if real_name is not None:
                    return row[real_name]
            return default

        raw = []
        for row in hdu.data:
            archive_file = decode(field(row, "ArchiveFileName", "ScienceArchiveFileName"))
            if not archive_file:
                continue
            program_id = decode(field(row, "ProgramID", "ProgrammeID"))
            obid = decode(field(row, "OBID", "OBId"))
            cenwav = finite_float(field(row, "CenWav", "CentralWavelength", default=None))
            timestamp = parse_time(archive_file)
            if timestamp is None:
                date = decode(field(row, "UTDate", "DateObs"))
                start = decode(field(row, "UTStart", "UT", "StartTime"))
                timestamp = parse_time(f"{date}T{start}") if date and start else None
            raw.append({
                "archive_file": archive_file,
                "program_id": program_id,
                "programme_root": programme_root(program_id),
                "obid": obid,
                "central_wavelength_nm": cenwav,
                "_timestamp": timestamp,
            })

    # ExposureInfo can contain multiple extracted-chip rows for one archive DP.
    unique: dict[str, dict[str, Any]] = {}
    for row in raw:
        dp = row["archive_file"]
        if dp not in unique:
            unique[dp] = row
            continue
        previous = unique[dp]
        for key in ("program_id", "obid", "programme_root"):
            if previous[key] and row[key] and previous[key] != row[key]:
                raise RuntimeError(f"Inconsistent {key} across repeated rows for {dp}")
        if previous["central_wavelength_nm"] is None:
            previous["central_wavelength_nm"] = row["central_wavelength_nm"]
        if previous["_timestamp"] is None:
            previous["_timestamp"] = row["_timestamp"]
    return list(unique.values())


def match_rahmani(exposures: list[dict[str, Any]]) -> list[dict[str, Any]]:
    output = []
    for n, published in enumerate(RAHMANI_2013_TIMES, start=1):
        expected = datetime.fromisoformat(published).replace(tzinfo=timezone.utc)
        candidates = []
        for item in exposures:
            observed = item["_timestamp"]
            if observed is None:
                continue
            delta = abs((observed - expected).total_seconds())
            if delta <= TOLERANCE_SECONDS:
                wave = item["central_wavelength_nm"]
                wave_penalty = abs(wave - 390.0) if wave is not None else 1e6
                arm_penalty = 0 if "(B)" in item["program_id"] else 1
                candidates.append((wave_penalty, arm_penalty, delta, item))
        if not candidates:
            raise RuntimeError(f"No coadd archive DP matches Rahmani Table 1 time {published}")
        candidates.sort(key=lambda item: item[:3])
        chosen = candidates[0]
        item = chosen[3]
        if not item["program_id"].startswith(RAHMANI_2013_PROGRAMME):
            raise RuntimeError(f"Matched DP does not belong to 185.A-0745: {item['archive_file']}")
        output.append({
            "rahmani_table1_row": n,
            "published_utc_start": published,
            "matched_archive_dp": item["archive_file"],
            "program_id": item["program_id"],
            "obid": item["obid"],
            "absolute_time_difference_seconds": chosen[2],
            "central_wavelength_nm": item["central_wavelength_nm"] if item["central_wavelength_nm"] is not None else "",
            "additional_same_time_dps": ";".join(c[3]["archive_file"] for c in candidates[1:]),
        })
    if len({row["published_utc_start"] for row in output}) != 19:
        raise RuntimeError("Rahmani Table 1 match list does not contain 19 unique times")
    if len({row["matched_archive_dp"] for row in output}) != 19:
        raise RuntimeError("Rahmani Table 1 did not resolve to 19 distinct preferred archive DPs")
    return output


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write empty audit table: {path}")
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    exposures = load_exposures(FITS_PATH)
    matches = match_rahmani(exposures)

    by_programme: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for item in exposures:
        by_programme[item["programme_root"]].append(item)

    programme_rows = []
    for programme, items in sorted(by_programme.items()):
        programme_rows.append({
            "programme_id": programme,
            "unique_science_archive_dps": len({i["archive_file"] for i in items}),
            "unique_ob_ids": len({i["obid"] for i in items if i["obid"]}),
            "archive_dp_ids": ";".join(sorted({i["archive_file"] for i in items})),
            "ob_ids": ";".join(sorted({i["obid"] for i in items if i["obid"]})),
        })

    roots = set(by_programme)
    missing = sorted(NOTERDAEME_2007_PROGRAMMES - roots)
    if missing:
        raise RuntimeError(f"Noterdaeme programme(s) missing from coadd: {missing}")
    if RAHMANI_2013_PROGRAMME not in roots:
        raise RuntimeError("Rahmani programme 185.A-0745 is missing from coadd")

    write_csv(OUT / "rahmani2013_exposure_matches.csv", matches)
    write_csv(OUT / "literature_program_overlap_summary.csv", programme_rows)

    programmes_of_interest = sorted(NOTERDAEME_2007_PROGRAMMES | {RAHMANI_2013_PROGRAMME})
    summary = {
        "status": "complete",
        "target": "HE 0027-1836 / J003023-181956",
        "fits_input": str(FITS_PATH.relative_to(ROOT)),
        "exposure_info_unique_archive_dp_count": len(exposures),
        "rahmani_2013": {
            "published_exposure_times": len(RAHMANI_2013_TIMES),
            "matched_distinct_preferred_archive_dps": len(matches),
            "tolerance_seconds": TOLERANCE_SECONDS,
            "max_absolute_timestamp_difference_seconds": max(r["absolute_time_difference_seconds"] for r in matches),
            "programme": RAHMANI_2013_PROGRAMME,
            "interpretation": "All 19 published exposure start times match archive DPs in the coadd ExposureInfo table. This is in-sample consistency, not independent validation.",
        },
        "noterdaeme_2007": {
            "published_programmes": sorted(NOTERDAEME_2007_PROGRAMMES),
            "programmes_present_in_coadd": sorted(NOTERDAEME_2007_PROGRAMMES & roots),
            "programme_counts": {
                p: next(row for row in programme_rows if row["programme_id"] == p)
                for p in sorted(NOTERDAEME_2007_PROGRAMMES)
            },
            "interpretation": "All three programmes named by Noterdaeme et al. (2007) are represented in the coadd ExposureInfo table. Its intrinsic-width result is not an independent prior for this coadd.",
        },
        "programme_summary": programme_rows,
        "overall_conclusion": "Both literature H2 width constraints used in the previous H2 fit are linked to observing programmes/exposures present in this coadd. The H2 comparison is an in-sample consistency/sensitivity check, not independent validation of the final science-object LSF or evidence of a non-Gaussian advantage.",
        "outputs": [
            "rahmani2013_exposure_matches.csv",
            "literature_program_overlap_summary.csv",
            "literature_exposure_overlap_audit_summary.json",
        ],
    }
    (OUT / "literature_exposure_overlap_audit_summary.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False), encoding="utf-8"
    )
    (OUT / "README.md").write_text(
        "# Literature exposure-overlap audit\n\n"
        "This audit matches the 19 Rahmani et al. (2013) Table 1 exposure start "
        "times to archive DP identifiers in the SQUAD coadd ExposureInfo table, "
        "then compares the programme IDs named by Noterdaeme et al. (2007) with "
        "those carried by the coadd. It establishes provenance overlap; it does "
        "not estimate an LSF.\n\n"
        "See the JSON summary and both CSV files.\n",
        encoding="utf-8",
    )
    print(json.dumps({
        "status": summary["status"],
        "coadd_unique_archive_dps": len(exposures),
        "rahmani_2013_matches": len(matches),
        "max_timestamp_difference_s": summary["rahmani_2013"]["max_absolute_timestamp_difference_seconds"],
        "noterdaeme_programme_counts": {
            p: (
                next(row for row in programme_rows if row["programme_id"] == p)["unique_science_archive_dps"],
                next(row for row in programme_rows if row["programme_id"] == p)["unique_ob_ids"],
            )
            for p in sorted(NOTERDAEME_2007_PROGRAMMES)
        },
        "overall_conclusion": summary["overall_conclusion"],
    }, indent=2), flush=True)


if __name__ == "__main__":
    main()
