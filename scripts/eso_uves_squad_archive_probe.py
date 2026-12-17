#!/usr/bin/env python3
"""Probe SQUAD DR1 ancillary reductions and ESO UVES IDP 2-D products for LSF evidence.

This does not change or claim the final SQUAD coadd LSF. It inventories released
intermediate CPL products, per-exposure UPL metadata, and IDP extracted 2-D
spectra, looking for retained LINE_TABLE / ThAr width diagnostics.
"""
from __future__ import annotations

import csv
import gzip
import json
import os
import re
import shutil
import tarfile
import time
import urllib.request
from pathlib import Path

from astropy.io import fits

ROOT = Path.cwd()
OUT = ROOT / "squad_archive_probe"
DOWNLOADS = OUT / "downloads"
EXTRACT = OUT / "reduction_extract"
REPORTS = OUT / "reports"
for directory in (DOWNLOADS, EXTRACT, REPORTS):
    directory.mkdir(parents=True, exist_ok=True)

HEADERS = {"User-Agent": "UVES-SQUAD-LSF-archive-probe/1.0"}

SOURCES = {
    # Official ESO ASSON2 reduction bundles for all three SQUAD DR1 Phase-3
    # products. IDs were resolved from phase3v2.product_files.
    "squad_reduction_j000149_tar": "https://dataportal.eso.org/dataPortal/file/ADP.2019-03-12T05:26:43.819",
    "squad_reduction_j003023_tar": "https://dataportal.eso.org/dataPortal/file/ADP.2019-03-12T05:26:43.870",
    "squad_reduction_j010516_tar": "https://dataportal.eso.org/dataPortal/file/ADP.2019-03-12T05:26:43.957",
    # Final coadded spectrum plus its UVES_popler UPL input/recipe file.
    "squad_final_spectrum_j003023_tar": "https://dataportal.eso.org/dataPortal/file/ADP.2019-03-12T05:26:43.869",
    # Exact red-lower and red-upper 2-D products for the J003023 target exposure.
    "idp_red_lower_2d": "https://dataportal.eso.org/dataPortal/file/ADP.2021-10-11T15:28:14.045",
    "idp_red_upper_2d": "https://dataportal.eso.org/dataPortal/file/ADP.2021-10-11T15:28:14.046",
}

TOKENS = (
    "line_table", "linetable", "wpol", "thar", "arc", "wave", "weight",
    "fxb", "errfxb", "sof", "upl", "uves_headsort", "uves_popler",
    "order_table", "master_bias", "master_flat",
)


def fetch(url: str, destination: Path, retries: int = 5) -> dict:
    last = None
    for attempt in range(retries):
        try:
            request = urllib.request.Request(
                url,
                headers={**HEADERS, "Accept": "application/octet-stream, */*"},
            )
            with urllib.request.urlopen(request, timeout=300) as response:
                content_type = response.headers.get("Content-Type", "")
                final_url = response.geturl()
                prefix = response.read(64)
                if len(prefix) < 64:
                    raise RuntimeError(
                        f"Downloaded response is suspiciously short ({len(prefix)} bytes); "
                        f"content-type={content_type}"
                    )
                destination.parent.mkdir(parents=True, exist_ok=True)
                with destination.open("wb") as output:
                    output.write(prefix)
                    shutil.copyfileobj(response, output, length=1024 * 1024)
            size_bytes = destination.stat().st_size
            # Detect an HTML error page returned with HTTP 200 before treating it as an archive/FITS file.
            first = destination.open("rb").read(16)
            if first.lstrip().lower().startswith((b"<!doctype", b"<html")):
                raise RuntimeError(
                    f"Archive endpoint returned HTML instead of a data file "
                    f"(content-type={content_type}, prefix={first!r})"
                )
            return {
                "url": url, "final_url": final_url, "content_type": content_type,
                "size_bytes": size_bytes, "saved_as": str(destination.relative_to(ROOT)),
                "prefix_hex": first.hex(),
            }
        except Exception as exc:
            last = repr(exc)
            destination.unlink(missing_ok=True)
            time.sleep(3 * (attempt + 1))
    raise RuntimeError(f"Failed to download {url}: {last}")


def safe_extract_name(name: str) -> Path | None:
    name = name.replace("\\", "/")
    p = Path(name)
    if p.is_absolute() or ".." in p.parts:
        return None
    return EXTRACT / p


def fits_path_openable(path: Path):
    """Return FITS HDU summary or an explicit parse error, including gzipped members."""
    open_path = path
    temp = None
    try:
        if path.suffix.lower() in {".gz", ".fz"}:
            open_path = path
        elif path.suffix.lower() == ".z":
            raw = path.read_bytes()
            if raw[:2] == b"\\x1f\\x8b":
                import tempfile
                fd, tmp = tempfile.mkstemp(suffix=".fits")
                os.close(fd)
                temp = Path(tmp)
                temp.write_bytes(gzip.decompress(raw))
                open_path = temp
            else:
                return {"path": str(path.relative_to(ROOT)), "error": "compressed .Z stream is not gzip"}
        with fits.open(open_path, memmap=False, ignore_missing_end=True) as hdul:
            hdu_rows = []
            all_columns = set()
            categories = []
            for i, hdu in enumerate(hdul):
                header = hdu.header
                category = (
                    header.get("HIERARCH ESO PRO CATG")
                    or header.get("PRO.CATG")
                    or header.get("HIERARCH ESO PRO CATG1")
                    or ""
                )
                if category:
                    categories.append(str(category))
                names = list(getattr(hdu.data, "names", []) or [])
                all_columns.update(str(x).upper() for x in names)
                wanted_header = {}
                for key in (
                    "INSTRUME", "DATE-OBS", "MJD-OBS", "ARCFILE", "ORIGFILE",
                    "HIERARCH ESO DPR CATG", "HIERARCH ESO DPR TYPE",
                    "HIERARCH ESO INS MODE", "HIERARCH ESO INS GRAT1 ENC",
                    "HIERARCH ESO INS GRAT2 ENC", "HIERARCH ESO INS SLIT1 NAME",
                    "HIERARCH ESO DET WIN1 BINX", "HIERARCH ESO DET WIN1 BINY",
                    "HIERARCH ESO PRO CATG", "HIERARCH ESO PRO REC1 RAW1 NAME",
                    "HIERARCH ESO QC RESOL",
                ):
                    value = header.get(key)
                    if value is not None:
                        wanted_header[key] = str(value)
                hdu_rows.append({
                    "index": i, "extname": str(header.get("EXTNAME", hdu.name)),
                    "naxis": int(header.get("NAXIS", 0) or 0),
                    "rows": len(hdu.data) if hdu.data is not None and hasattr(hdu.data, "__len__") else None,
                    "columns": names,
                    "category": str(category) if category else "",
                    "header": wanted_header,
                })
            return {
                "path": str(path.relative_to(ROOT)),
                "size_bytes": path.stat().st_size,
                "categories": sorted(set(categories)),
                "columns_union": sorted(all_columns),
                "line_table_signature": {"WAVEC", "XWIDTH", "PIXEL"}.issubset(all_columns),
                "has_line_selection": bool({"NLINSOL", "SELECT"} & all_columns),
                "hdus": hdu_rows,
            }
    except Exception as exc:
        return {"path": str(path.relative_to(ROOT)), "size_bytes": path.stat().st_size, "error": repr(exc)}
    finally:
        if temp is not None:
            temp.unlink(missing_ok=True)


def main():
    downloads = {}
    for key, url in SOURCES.items():
        dest = DOWNLOADS / (key + (".tar.gz" if key.endswith("_tar") else ".fits"))
        downloads[key] = fetch(url, dest)

    reduction_archives = [
        ("J000149-015939", DOWNLOADS / "squad_reduction_j000149_tar.tar.gz"),
        ("J003023-181956", DOWNLOADS / "squad_reduction_j003023_tar.tar.gz"),
        ("J010516-184642", DOWNLOADS / "squad_reduction_j010516_tar.tar.gz"),
    ]
    final_spectrum_archives = [
        ("J003023-181956-final-spectrum", DOWNLOADS / "squad_final_spectrum_j003023_tar.tar.gz"),
    ]
    manifests = {}
    extracted = []
    # Each ASSON2 archive contains the original CPL products and raw-input
    # metadata for one SQUAD quasar. Keep each target in its own extraction root.
    for target_name, archive_path in reduction_archives + final_spectrum_archives:
        key = target_name
        with tarfile.open(archive_path, "r:gz") as archive:
            members = archive.getmembers()
            rows = []
            for member in members:
                name = member.name
                lower = name.lower()
                is_fits = lower.endswith((".fits", ".fit", ".fits.gz", ".fits.fz", ".fits.z"))
                is_text = lower.endswith((".upl", ".sof", ".txt", ".log", ".dat", ".csh", ".sh", ".cfg"))
                rows.append({
                    "name": name, "size_bytes": member.size, "type": "dir" if member.isdir() else "file",
                    "fits_candidate": is_fits,
                    "text_candidate": is_text,
                    "keyword_candidate": any(token in lower for token in TOKENS),
                })
                # Extract all FITS-like files plus all small pipeline metadata/scripts.
                if not member.isfile() or not (is_fits or (is_text and member.size <= 5_000_000)):
                    continue
                target = safe_extract_name(f"{key}/{name}")
                if target is None:
                    continue
                target.parent.mkdir(parents=True, exist_ok=True)
                source = archive.extractfile(member)
                if source is None:
                    continue
                with source, target.open("wb") as output:
                    shutil.copyfileobj(source, output)
                extracted.append({
                    "archive": key, "member": name, "size_bytes": member.size,
                    "path": str(target.relative_to(ROOT)), "fits_candidate": is_fits,
                    "keyword_candidate": any(token in lower for token in TOKENS),
                })
            manifests[key] = {
                "archive": str(archive_path.relative_to(ROOT)),
                "members_total": len(members),
                "fits_like_files": sum(row["fits_candidate"] for row in rows),
                "text_metadata_files": sum(row["text_candidate"] for row in rows),
                "keyword_candidates": sum(row["keyword_candidate"] for row in rows),
                "manifest": rows,
            }

    fits_files = []
    for row in extracted:
        if row["fits_candidate"]:
            path = ROOT / row["path"]
            result = fits_path_openable(path)
            result["source_archive"] = row["archive"]
            result["archive_member"] = row["member"]
            fits_files.append(result)

    idp_files = []
    for key in ("idp_red_lower_2d", "idp_red_upper_2d"):
        path = DOWNLOADS / (key + ".fits")
        idp_files.append({"key": key, **fits_path_openable(path)})

    # Find and copy only the most useful line-table/profile candidates into a compact artifact folder.
    candidate_paths = set()
    for result in fits_files:
        cols = set(result.get("columns_union", []))
        cats = " ".join(result.get("categories", [])).upper()
        path = result.get("path")
        if path and (
            result.get("line_table_signature")
            or "LINE_TABLE" in cats
            or ({"WAVEC", "XWIDTH", "PIXEL"} <= cols)
            or any(token in path.lower() for token in ("wpol", "weights_", "fxb_"))
            or ("J003023-181956-final-spectrum" in path and path.lower().endswith(".fits"))
        ):
            candidate_paths.add(path)
    compact = OUT / "selected_products"
    compact.mkdir(parents=True, exist_ok=True)
    copied = []
    for rel in sorted(candidate_paths):
        source = ROOT / rel
        name = re.sub(r"[^A-Za-z0-9_.-]+", "_", rel.replace("/", "__"))
        target = compact / name
        shutil.copy2(source, target)
        copied.append({"source": rel, "artifact_path": str(target.relative_to(ROOT)), "size_bytes": target.stat().st_size})

    # Preserve text instructions and the UPL file names/brief metadata. Avoid duplicating the entire tar archive.
    text_members = [row for row in extracted if not row["fits_candidate"]]
    metadata_text = []
    for row in text_members:
        path = ROOT / row["path"]
        lower = row["member"].lower()
        if lower.endswith((".upl", ".sof", ".txt", ".log")):
            try:
                content = path.read_text(encoding="utf-8", errors="replace")
            except Exception:
                continue
            metadata_text.append({
                "archive": row["archive"], "member": row["member"],
                "size_bytes": row["size_bytes"], "content": content[:2_000_000],
            })

    summary = {
        "status": "complete",
        "goal": "Inspect the official ESO ASSON2 reduction archives for all three SQUAD DR1 targets and the exact J003023 red-chip IDP 2-D products for retained LINE_TABLE, weights, ThAr, UPL, and reduction-script evidence.",
        "squad_phase3_products": {
            "J000149-015939": {
                "product_id": "ADP.2019-03-12T05:26:43.817",
                "reduction_ancillary_id": "ADP.2019-03-12T05:26:43.819",
                "provenance_science_exposures": 12,
            },
            "J003023-181956": {
                "product_id": "ADP.2019-03-12T05:26:43.868",
                "reduction_ancillary_id": "ADP.2019-03-12T05:26:43.870",
                "provenance_science_exposures": 56,
            },
            "J010516-184642": {
                "product_id": "ADP.2019-03-12T05:26:43.955",
                "reduction_ancillary_id": "ADP.2019-03-12T05:26:43.957",
                "provenance_science_exposures": 8,
            },
        },
        "idp_2d_parent_product": "ADP.2021-10-11T15:28:14.044",
        "idp_red_lower_file": "ADP.2021-10-11T15:28:14.045",
        "idp_red_upper_file": "ADP.2021-10-11T15:28:14.046",
        "squad_final_spectrum_ancillary": {
            "target": "J003023-181956",
            "archive_id": "ADP.2019-03-12T05:26:43.869",
            "purpose": "Inspect the final coadded FITS spectrum and the UPL file used by UVES_popler to build the coadd.",
        },
        "downloads": downloads,
        "archive_summaries": manifests,
        "extracted_file_count": len(extracted),
        "fits_inventory_count": len(fits_files),
        "line_table_candidates": [
            row for row in fits_files if row.get("line_table_signature") or "LINE_TABLE" in " ".join(row.get("categories", [])).upper()
        ],
        "weighted_extraction_file_candidates": [
            row for row in fits_files if any(t in row.get("path", "").lower() for t in ("weights_", "fxb_", "errfxb", "wpol"))
        ],
        "fits_inventory": fits_files,
        "idp_2d_products": idp_files,
        "metadata_text_files": metadata_text,
        "selected_products": copied,
        "scientific_limits": [
            "An archived ThAr LINE_TABLE is a calibration-line diagnostic, not automatically the effective coadded SQUAD LSF.",
            "A product's exact category, raw parent, arm, chip, binning, slit and reduction settings must remain attached to every line-width sample.",
            "The final-spectrum UPL records the UVES_popler inputs and coaddition settings; its contents must be interpreted alongside the per-exposure WFXB and LINE_TABLE products.",
            "UVES_popler's per-exposure resolution model combines ThAr line widths, slit projection and seeing; the combined SQUAD response still requires validation against actual contributing exposures and coaddition.",
        ],
    }
    (REPORTS / "squad_archive_probe_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    with (REPORTS / "squad_archive_manifest.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=[
            "archive", "member", "size_bytes", "path", "fits_candidate", "keyword_candidate"
        ])
        writer.writeheader()
        writer.writerows(extracted)
    print(json.dumps({
        "status": summary["status"],
        "downloads": downloads,
        "archive_summaries": {
            key: {k: v for k, v in value.items() if k != "manifest"}
            for key, value in manifests.items()
        },
        "line_table_candidates": summary["line_table_candidates"],
        "weighted_extraction_file_candidates": summary["weighted_extraction_file_candidates"],
        "idp_2d_products": idp_files,
        "selected_products": copied,
    }, indent=2), flush=True)


if __name__ == "__main__":
    main()
