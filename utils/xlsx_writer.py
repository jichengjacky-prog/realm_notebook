#!/usr/bin/env python3
"""Minimal, dependency-free .xlsx writer.

Neither ``openpyxl`` nor ``xlsxwriter`` is installed in the environments used by
this project, so this writes the OOXML package directly with :mod:`zipfile`.
Supported: several sheets, a bold header row, optional column widths, numbers
stored as numbers and everything else as inline strings.
"""

from __future__ import annotations

import re
import zipfile
from xml.sax.saxutils import escape

STYLES = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<styleSheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">
  <fonts count="2">
    <font><sz val="11"/><name val="Calibri"/></font>
    <font><b/><sz val="11"/><name val="Calibri"/></font>
  </fonts>
  <fills count="2">
    <fill><patternFill patternType="none"/></fill>
    <fill><patternFill patternType="gray125"/></fill>
  </fills>
  <borders count="1"><border><left/><right/><top/><bottom/><diagonal/></border></borders>
  <cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs>
  <cellXfs count="2">
    <xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/>
    <xf numFmtId="0" fontId="1" fillId="0" borderId="0" xfId="0" applyFont="1"/>
  </cellXfs>
  <cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles>
</styleSheet>
"""

ROOT_RELS = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/>
</Relationships>
"""

INVALID_SHEET_CHARS = re.compile(r"[:\\/?*\[\]]")


def column_letter(index: int) -> str:
    """1-based column index -> spreadsheet letter(s)."""
    letters = ""
    while index > 0:
        index, remainder = divmod(index - 1, 26)
        letters = chr(ord("A") + remainder) + letters
    return letters


def safe_sheet_name(name: str, used: set[str]) -> str:
    """Excel sheet names: <=31 chars, no []:*?/\\, and unique."""
    cleaned = INVALID_SHEET_CHARS.sub("-", name).strip() or "Sheet"
    cleaned = cleaned[:31]
    candidate, suffix = cleaned, 2
    while candidate.lower() in used:
        tail = f" ({suffix})"
        candidate = cleaned[: 31 - len(tail)] + tail
        suffix += 1
    used.add(candidate.lower())
    return candidate


def _cell(reference: str, value, style: int) -> str:
    if value is None or value == "":
        return f'<c r="{reference}" s="{style}"/>' if style else ""
    if isinstance(value, bool):
        value = int(value)
    if isinstance(value, (int, float)):
        return f'<c r="{reference}" s="{style}"><v>{value}</v></c>'
    text = escape(str(value))
    return f'<c r="{reference}" s="{style}" t="inlineStr"><is><t xml:space="preserve">{text}</t></is></c>'


def _sheet_xml(header: list[str], rows: list[list], widths: list[float] | None) -> str:
    parts: list[str] = []
    if widths:
        parts.append("<cols>")
        for index, width in enumerate(widths, 1):
            parts.append(f'<col min="{index}" max="{index}" width="{width}" customWidth="1"/>')
        parts.append("</cols>")

    parts.append("<sheetData>")
    if header:
        parts.append('<row r="1">')
        for index, name in enumerate(header, 1):
            parts.append(_cell(f"{column_letter(index)}1", name, 1))
        parts.append("</row>")
    offset = 1 if header else 0
    for row_index, row in enumerate(rows, 1 + offset):
        parts.append(f'<row r="{row_index}">')
        for column_index, value in enumerate(row, 1):
            parts.append(_cell(f"{column_letter(column_index)}{row_index}", value, 0))
        parts.append("</row>")
    parts.append("</sheetData>")

    return (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
        '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
        'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">\n'
        + "\n".join(parts) + "\n</worksheet>\n"
    )


def write_workbook(path, sheets: list[dict]) -> None:
    """Write a multi-sheet .xlsx.

    Each sheet is ``{"name": str, "header": [...], "rows": [[...]], "widths": [...]}``.
    """
    used: set[str] = set()
    entries = []
    for sheet in sheets:
        entries.append(
            {
                "name": safe_sheet_name(sheet["name"], used),
                "header": sheet.get("header") or [],
                "rows": sheet.get("rows") or [],
                "widths": sheet.get("widths"),
            }
        )

    overrides = "".join(
        f'<Override PartName="/xl/worksheets/sheet{i}.xml" '
        'ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>'
        for i in range(1, len(entries) + 1)
    )
    content_types = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
        '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">\n'
        '  <Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>\n'
        '  <Default Extension="xml" ContentType="application/xml"/>\n'
        '  <Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>\n'
        + overrides + "\n"
        '  <Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>\n'
        "</Types>\n"
    )

    sheet_tags = "".join(
        f'<sheet name="{escape(e["name"])}" sheetId="{i}" r:id="rId{i}"/>'
        for i, e in enumerate(entries, 1)
    )
    workbook = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
        '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
        'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">\n'
        f"  <sheets>{sheet_tags}</sheets>\n</workbook>\n"
    )

    rel_tags = "".join(
        f'<Relationship Id="rId{i}" '
        'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" '
        f'Target="worksheets/sheet{i}.xml"/>'
        for i in range(1, len(entries) + 1)
    )
    rel_tags += (
        f'<Relationship Id="rId{len(entries) + 1}" '
        'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" '
        'Target="styles.xml"/>'
    )
    workbook_rels = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        + rel_tags + "</Relationships>\n"
    )

    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as archive:
        archive.writestr("[Content_Types].xml", content_types)
        archive.writestr("_rels/.rels", ROOT_RELS)
        archive.writestr("xl/workbook.xml", workbook)
        archive.writestr("xl/_rels/workbook.xml.rels", workbook_rels)
        archive.writestr("xl/styles.xml", STYLES)
        for i, entry in enumerate(entries, 1):
            archive.writestr(
                f"xl/worksheets/sheet{i}.xml",
                _sheet_xml(entry["header"], entry["rows"], entry["widths"]),
            )


def write_xlsx(path, header, rows, sheet_name="Sheet1", widths=None) -> None:
    """Write a single-sheet .xlsx (thin wrapper around :func:`write_workbook`)."""
    write_workbook(path, [{"name": sheet_name, "header": header, "rows": rows,
                           "widths": widths}])
