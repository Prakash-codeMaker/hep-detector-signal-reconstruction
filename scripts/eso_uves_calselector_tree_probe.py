#!/usr/bin/env python3
"""Probe ESO CalSelector's full association-tree XML and fetch one UVES cascade."""
from __future__ import annotations

import csv
import json
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path.cwd()
OUT = ROOT / "uves_association_probe"
RAW_OUT = OUT / "raw_inputs"
OUT.mkdir(parents=True, exist_ok=True)
RAW_OUT.mkdir(parents=True, exist_ok=True)

SCIENCE_DP_ID = "UVES.2003-11-02T00:00:09.559"
DATALINK_URL = "https://archive.eso.org/datalink/links"
HEADERS = {"User-Agent": "UVES-SQUAD-calibration-cascade-audit/1.0"}
NEEDED_CATEGORIES = {
    "BIAS_BLUE", "ARC_LAMP_FORM_BLUE", "ORDER_FLAT_BLUE", "FLAT_BLUE",
    "ARC_LAMP_BLUE", "LINE_REFER_TABLE", "LINE_INTMON_TABLE",
}


def fetch(url: str, timeout: int = 180, retries: int = 4) -> tuple[bytes, dict]:
    error = None
    for attempt in range(retries):
        try:
            request = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(request, timeout=timeout) as response:
                payload = response.read()
                return payload, {
                    "status": response.status,
                    "content_type": response.headers.get("Content-Type", ""),
                    "content_length_header": response.headers.get("Content-Length", ""),
                    "bytes_received": len(payload),
                    "final_url": response.geturl(),
                }
        except Exception as exc:
            error = str(exc)
            if attempt + 1 < retries:
                time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"GET failed after {retries} attempts: {url}: {error}")


def parse_votable(payload: bytes) -> list[dict]:
    root = ET.fromstring(payload)
    ns = {"v": "http://www.ivoa.net/xml/VOTable/v1.3"}
    fields = [field.attrib.get("name", f"col{i}") for i, field in enumerate(root.findall(".//v:FIELD", ns))]
    out = []
    for tr in root.findall(".//v:TR", ns):
        values = [(td.text or "").strip() for td in tr.findall("v:TD", ns)]
        out.append(dict(zip(fields, values)))
    return out


def local_name(tag: str) -> str:
    return tag.rsplit("}", 1)[-1]


def flatten_association_tree(payload: bytes) -> tuple[list[dict], list[dict]]:
    root = ET.fromstring(payload)
    associations, files = [], []
    for node in root.iter():
        if local_name(node.tag).lower() != "association":
            continue
        depth = 0
        parent = node
        while parent is not None:
            parent = None
        attrs = dict(node.attrib)
        associations.append({"association_index": len(associations), **attrs})
        for child in node.iter():
            if local_name(child.tag).lower() == "file":
                files.append({
                    "association_index": len(associations) - 1,
                    "association_category": attrs.get("category", ""),
                    "association_type": attrs.get("type", ""),
                    **dict(child.attrib),
                    "text": (child.text or "").strip(),
                })
    return associations, files


def safe_name(category: str, dp_id: str) -> str:
    return category + "__" + dp_id.replace(":", "-").replace("/", "_") + ".fits"


def main() -> None:
    identifier = f"ivo://eso.org/ID?{SCIENCE_DP_ID}"
    query = urllib.parse.urlencode({
        "ID": identifier,
        "eso_download": "calSelector_raw2master",
    })
    datalink_url = DATALINK_URL + "?" + query
    votable, dl_response = fetch(datalink_url)
    (OUT / "calselector_raw2master.vot.xml").write_bytes(votable)
    rows = parse_votable(votable)

    main_row = next((r for r in rows if r.get("semantics") == "#this"), {})
    calibrations = [r for r in rows if r.get("semantics") == "#calibration"]
    tree_rows = [
        r for r in rows
        if r.get("eso_category", "").upper() == "ASSOCIATION_TREE"
        or "calselector_raw2raw" in r.get("semantics", "").lower()
        or "calselector_raw2master" in r.get("semantics", "").lower()
    ]

    tree_result = {"found": False, "row": None, "fetch": None, "association_nodes": [], "files": []}
    for tree_row in tree_rows:
        url = tree_row.get("access_url", "")
        if not url:
            continue
        try:
            tree_payload, tree_response = fetch(url)
            (OUT / "association_tree.xml").write_bytes(tree_payload)
            assoc_nodes, file_nodes = flatten_association_tree(tree_payload)
            tree_result = {
                "found": True,
                "row": tree_row,
                "fetch": tree_response,
                "association_nodes": assoc_nodes,
                "files": file_nodes,
            }
            break
        except Exception as exc:
            tree_result = {"found": True, "row": tree_row, "fetch_error": str(exc),
                           "association_nodes": [], "files": []}

    category_counts = {}
    by_category = {}
    for row in calibrations:
        category = row.get("eso_category", "") or "UNKNOWN"
        category_counts[category] = category_counts.get(category, 0) + 1
        by_category.setdefault(category, []).append(row)

    download_logs = []
    for category in sorted(NEEDED_CATEGORIES):
        selected = by_category.get(category, [])
        for index, row in enumerate(selected):
            dp_id = row.get("dp_id") or row.get("access_url", "").rsplit("/", 1)[-1]
            url = row.get("access_url", "")
            if not url:
                download_logs.append({"category": category, "dp_id": dp_id, "status": "missing_url"})
                continue
            dest = RAW_OUT / safe_name(category, dp_id)
            try:
                payload, response_meta = fetch(url)
                dest.write_bytes(payload)
                download_logs.append({
                    "category": category, "dp_id": dp_id, "status": "downloaded",
                    "path": str(dest.relative_to(ROOT)), **response_meta,
                })
                print(f"Downloaded {category} {dp_id}: {len(payload)} bytes", flush=True)
            except Exception as exc:
                download_logs.append({
                    "category": category, "dp_id": dp_id, "status": "error", "error": str(exc),
                })
                print(f"Download failed {category} {dp_id}: {exc}", flush=True)

    report = {
        "science_dp_id": SCIENCE_DP_ID,
        "requested_mode": "Raw2Master",
        "datalink_url": datalink_url,
        "datalink_response": dl_response,
        "main_row": main_row,
        "main_flags": {
            key: value for key, value in __import__("re").findall(
                r'([A-Za-z_][A-Za-z0-9_]*)="([^"]*)"', main_row.get("description", "")
            )
        },
        "total_votable_rows": len(rows),
        "calibration_rows": len(calibrations),
        "calibration_category_counts": category_counts,
        "association_tree": tree_result,
        "download_summary": {
            "requested_files": sum(len(by_category.get(x, [])) for x in NEEDED_CATEGORIES),
            "downloaded_files": sum(x.get("status") == "downloaded" for x in download_logs),
            "failed_files": sum(x.get("status") != "downloaded" for x in download_logs),
            "downloaded_bytes": sum(x.get("bytes_received", 0) for x in download_logs),
            "by_category": {
                cat: {
                    "requested": len(by_category.get(cat, [])),
                    "downloaded": sum(x.get("category") == cat and x.get("status") == "downloaded" for x in download_logs),
                    "failed": sum(x.get("category") == cat and x.get("status") != "downloaded" for x in download_logs),
                } for cat in sorted(NEEDED_CATEGORIES)
            },
        },
        "downloads": download_logs,
        "limitations": [
            "The association tree is authoritative for the returned CalSelector graph; the flat DataLink list alone does not encode all edges.",
            "A successful raw-frame download does not itself prove that the file is the correct pipeline input for every recipe; inspect tree and FITS headers.",
            "This probe tests only one representative science DP.ID and the BLUE arm; it is not a complete audit of all 76 science exposures or both UVES arms.",
            "The downloaded assets are raw frames and static line tables, not processed LINE_TABLE products.",
        ],
    }
    (OUT / "association_tree_probe.json").write_text(json.dumps(report, indent=2))
    with (OUT / "datalink_rows.csv").open("w", newline="", encoding="utf-8") as handle:
        fields = list(dict.fromkeys(k for row in rows for k in row.keys()))
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    with (OUT / "raw_input_download_log.csv").open("w", newline="", encoding="utf-8") as handle:
        fields = list(dict.fromkeys(k for row in download_logs for k in row.keys()))
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(download_logs)
    print("UVES_ASSOCIATION_TREE_PROBE=" + json.dumps({
        "main_description": main_row.get("description", ""),
        "tree_found": tree_result["found"],
        "tree_nodes": len(tree_result.get("association_nodes", [])),
        "tree_files": len(tree_result.get("files", [])),
        "download_summary": report["download_summary"],
    }), flush=True)


if __name__ == "__main__":
    main()
