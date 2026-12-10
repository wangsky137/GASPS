#!/usr/bin/env python3
"""Extract Supplementary Data 1 clinical fields without third-party packages."""

from __future__ import annotations

import csv
import re
import sys
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path, PurePosixPath

MAIN_NS = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
REL_NS = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
PKG_REL_NS = "http://schemas.openxmlformats.org/package/2006/relationships"
NS = {"m": MAIN_NS, "r": REL_NS, "p": PKG_REL_NS}


def column_letters(cell_reference: str) -> str:
    match = re.match(r"[A-Z]+", cell_reference)
    if match is None:
        raise ValueError(f"Invalid cell reference: {cell_reference}")
    return match.group(0)


def normalize_text(value: str) -> str:
    """Collapse spreadsheet line breaks and repeated whitespace for TSV safety."""
    return " ".join(value.split())


def shared_strings(archive: zipfile.ZipFile) -> list[str]:
    root = ET.fromstring(archive.read("xl/sharedStrings.xml"))
    return [
        "".join(node.text or "" for node in item.findall(".//m:t", NS))
        for item in root.findall("m:si", NS)
    ]


def sheet_path(archive: zipfile.ZipFile, sheet_name: str) -> str:
    workbook = ET.fromstring(archive.read("xl/workbook.xml"))
    relationship_id = None
    for sheet in workbook.findall(".//m:sheet", NS):
        if sheet.get("name") == sheet_name:
            relationship_id = sheet.get(f"{{{REL_NS}}}id")
            break
    if relationship_id is None:
        raise ValueError(f"Worksheet not found: {sheet_name}")

    relationships = ET.fromstring(archive.read("xl/_rels/workbook.xml.rels"))
    for relationship in relationships.findall("p:Relationship", NS):
        if relationship.get("Id") == relationship_id:
            target = relationship.get("Target")
            if target is None:
                break
            return str(PurePosixPath("xl") / target)
    raise ValueError(f"Worksheet relationship not found: {sheet_name}")


def cell_value(cell: ET.Element, strings: list[str]) -> str:
    cell_type = cell.get("t")
    if cell_type == "inlineStr":
        return "".join(node.text or "" for node in cell.findall(".//m:t", NS))
    value = cell.find("m:v", NS)
    if value is None or value.text is None:
        return ""
    if cell_type == "s":
        return strings[int(value.text)]
    return value.text


def main() -> int:
    if len(sys.argv) != 3:
        print(f"Usage: {Path(sys.argv[0]).name} INPUT.xlsx OUTPUT.tsv", file=sys.stderr)
        return 2

    input_path = Path(sys.argv[1])
    output_path = Path(sys.argv[2])
    selected_columns = ["A", "M", "N", "O", "P", "Q", "R", "S"]

    with zipfile.ZipFile(input_path) as archive:
        strings = shared_strings(archive)
        worksheet = ET.fromstring(
            archive.read(sheet_path(archive, "Supplementary Data 1"))
        )
        rows: dict[int, dict[str, str]] = {}
        for row in worksheet.findall(".//m:sheetData/m:row", NS):
            row_number = int(row.get("r", "0"))
            rows[row_number] = {
                column_letters(cell.get("r", "")): normalize_text(cell_value(cell, strings))
                for cell in row.findall("m:c", NS)
            }

    headers = [rows[2].get(column, "") for column in selected_columns]
    expected_headers = [
        "Patient number",
        "Sex",
        "Age range",
        "Broad cancer",
        "Cancer type",
        "Stage",
        "Smoking history",
        "Location",
    ]
    normalized_headers = [normalize_text(header) for header in headers]
    if normalized_headers != expected_headers:
        raise ValueError(
            f"Unexpected clinical headers: {normalized_headers!r}; source workbook may have changed"
        )

    records = []
    for row_number in sorted(rows):
        patient = rows[row_number].get("A", "")
        if re.fullmatch(r"Patient\s+\d+", normalize_text(patient)):
            records.append([rows[row_number].get(column, "") for column in selected_columns])
    if len(records) != 25:
        raise ValueError(f"Expected 25 patient records; found {len(records)}")

    output_path.parent.mkdir(parents=True, exist_ok=True)
    temporary_path = output_path.with_suffix(output_path.suffix + ".part")
    with temporary_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(expected_headers)
        writer.writerows(records)
    temporary_path.replace(output_path)
    print(f"Wrote {len(records)} records to {output_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
