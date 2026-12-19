#!/usr/bin/env python3
"""Dependency-free xlsx reader: list sheets, or dump a sheet as TSV.

No openpyxl in this environment; an .xlsx is a zip of XML, so parse it directly.
Handles shared strings, inline strings, and numbers.

Usage:
  scripts/xlsx_sheets.py FILE                 # sheet names + dimensions
  scripts/xlsx_sheets.py FILE SHEET [MAXROWS] # dump sheet rows as TSV
"""
import re
import sys
import zipfile
import xml.etree.ElementTree as ET

NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
RNS = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"


def col_index(ref):
    m = re.match(r"([A-Z]+)", ref or "")
    if not m:
        return 0
    n = 0
    for ch in m.group(1):
        n = n * 26 + (ord(ch) - 64)
    return n - 1


def shared_strings(z):
    if "xl/sharedStrings.xml" not in z.namelist():
        return []
    root = ET.fromstring(z.read("xl/sharedStrings.xml"))
    out = []
    for si in root.findall(f"{NS}si"):
        out.append("".join(t.text or "" for t in si.iter(f"{NS}t")))
    return out


def sheet_map(z):
    wb = ET.fromstring(z.read("xl/workbook.xml"))
    rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
    rid2target = {}
    for r in rels:
        rid2target[r.get("Id")] = r.get("Target")
    out = []
    for sh in wb.find(f"{NS}sheets"):
        rid = sh.get(f"{RNS}id")
        tgt = rid2target.get(rid, "")
        if not tgt.startswith("xl/"):
            tgt = "xl/" + tgt.lstrip("/")
        out.append((sh.get("name"), tgt))
    return out


def read_sheet(z, path, ss, maxrows=None):
    root = ET.fromstring(z.read(path))
    rows = []
    for r in root.iter(f"{NS}row"):
        cells = {}
        for c in r.findall(f"{NS}c"):
            ref = c.get("r")
            t = c.get("t")
            v = c.find(f"{NS}v")
            isel = c.find(f"{NS}is")
            if t == "s" and v is not None:
                val = ss[int(v.text)] if v.text and int(v.text) < len(ss) else ""
            elif t == "inlineStr" and isel is not None:
                val = "".join(x.text or "" for x in isel.iter(f"{NS}t"))
            elif v is not None:
                val = v.text
            else:
                val = ""
            cells[col_index(ref)] = val
        if cells:
            width = max(cells) + 1
            rows.append([cells.get(i, "") for i in range(width)])
        else:
            rows.append([])
        if maxrows and len(rows) >= maxrows:
            break
    return rows


def main():
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    path = sys.argv[1]
    with zipfile.ZipFile(path) as z:
        ss = shared_strings(z)
        sheets = sheet_map(z)
        if len(sys.argv) == 2:
            print(f"{path}: {len(sheets)} sheets, {len(ss)} shared strings")
            for name, tgt in sheets:
                try:
                    rows = read_sheet(z, tgt, ss)
                    ncols = max((len(r) for r in rows), default=0)
                    print(f"  - {name!r:38s} rows={len(rows):<6} cols={ncols}  ({tgt})")
                except KeyError:
                    print(f"  - {name!r:38s} MISSING {tgt}")
            return
        want = sys.argv[2]
        maxrows = int(sys.argv[3]) if len(sys.argv) > 3 else None
        for name, tgt in sheets:
            if name == want or want == "*":
                print(f"### {name}")
                for row in read_sheet(z, tgt, ss, maxrows):
                    print("\t".join(str(x).replace("\t", " ") for x in row))


if __name__ == "__main__":
    main()
