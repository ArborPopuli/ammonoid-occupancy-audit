#!/usr/bin/env python3
"""Parse the Westermann Morphospace Appendix workbook (Ritterbush & Bottjer 2012).

Input : data/g0/Westermann_Appendix_ABD.xlsx  (LibreOffice conversion of the
        Dryad original Westermann_Appendix_ABD.xls; md5 of xls:
        9303becddb67c5f9315d6e5720c620de)
Output: data/g0/westermann_appendixA_measurements.csv
        data/g0/westermann_appendixD_example_datasets.csv
        data/g0/westermann_slice_summary.csv
and prints the slice-estimability verdict (frozen rule: >=30 specimens AND
>=5 genera per slice).

Sheet naming caveat (author's workbook, shipped as-is):
- sheet "Supplementary Applendix A" = Appendix A: monograph measurements
  (stages, regions, genera; old-equation columns N-S; no U/Th/w columns).
- sheet "Supplementary Appendix B" = scaling constants + morphotype cluster
  specimens (Treatise), NOT an occurrence table.
- sheet "Supplementary Appendix D" = internal title "Appendix B: Example
  application datasets": four literature blocks with raw U/Th/w and scaled
  coordinates (percent columns Q,R,S = serpenticone, oxycone, sphaerocone).
"""
import csv
import os
import re
import sys
import zipfile
import xml.etree.ElementTree as ET
from collections import Counter, OrderedDict

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
G0 = os.path.join(ROOT, "data", "g0")
XLSX = os.path.join(G0, "Westermann_Appendix_ABD.xlsx")
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


def load_xlsx(path):
    z = zipfile.ZipFile(path)
    shared = []
    if "xl/sharedStrings.xml" in z.namelist():
        sst = ET.fromstring(z.read("xl/sharedStrings.xml"))
        for si in sst.findall(NS + "si"):
            shared.append("".join(t.text or "" for t in si.iter(NS + "t")))
    wb = ET.fromstring(z.read("xl/workbook.xml"))
    rels = {r.attrib["Id"]: r.attrib["Target"]
            for r in ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))}
    sheets = OrderedDict()
    for s in wb.find(NS + "sheets"):
        rid = s.attrib["{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"]
        target = "xl/" + rels[rid].lstrip("/")
        root = ET.fromstring(z.read(target))
        rows = {}
        for row in root.iter(NS + "row"):
            rnum = int(row.attrib["r"])
            cells = {}
            for c in row.findall(NS + "c"):
                col = re.match(r"([A-Z]+)", c.attrib["r"]).group(1)
                t = c.attrib.get("t")
                v = c.find(NS + "v")
                isel = c.find(NS + "is")
                if t == "s" and v is not None:
                    val = shared[int(v.text)]
                elif t == "inlineStr" and isel is not None:
                    val = "".join(x.text or "" for x in isel.iter(NS + "t"))
                elif v is not None:
                    val = v.text
                else:
                    val = None
                if val not in (None, ""):
                    cells[col] = val
            if cells:
                rows[rnum] = cells
        sheets[s.attrib["name"]] = rows
    return sheets


def fnum(x):
    if x in (None, ""):
        return None
    try:
        return float(x)
    except ValueError:
        return None


def write_csv(path, fieldnames, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames)
        w.writeheader()
        for r in rows:
            w.writerow(r)


def parse_appendix_a(sheets):
    S = sheets["Supplementary Applendix A"]
    out = []
    for r in sorted(S):
        if r < 4:
            continue
        row = S[r]
        if not row.get("F"):
            continue
        out.append({
            "excel_row": r,
            "stage": (row.get("A") or "").strip(),
            "region_country": (row.get("B") or "").strip(),
            "monograph": (row.get("C") or "").strip(),
            "plate": row.get("D", ""), "specimen_no": row.get("E", ""),
            "genus": (row.get("F") or "").strip(),
            "species": (row.get("G") or "").strip(),
            "d_mm": row.get("H", ""), "e_mm": row.get("I", ""),
            "a_mm": row.get("J", ""), "a_prime_mm": row.get("K", ""),
            "a_double_prime_mm": row.get("L", ""), "b_mm": row.get("M", ""),
            "eq1_(d-a)/d": row.get("N", ""), "eq2_UD/D": row.get("O", ""),
            "eq3_(e-a')/e": row.get("P", ""), "eq6_a/a''": row.get("Q", ""),
            "eq7_(d/e)^2": row.get("R", ""), "eq8_(a/a')^2": row.get("S", ""),
        })
    return out


def parse_appendix_d(sheets):
    S = sheets["Supplementary Appendix D"]
    out = []
    block = None
    for r in sorted(S):
        row = S[r]
        # a block header row: column A holds a source label AND column D holds a specimen
        if r >= 4 and row.get("D") and row.get("F"):
            if row.get("A"):
                block = row["A"].strip()
            D, d, a, ap, b = (fnum(row.get(c)) for c in ("F", "G", "H", "I", "J"))
            if D is None or a is None or ap is None or b is None:
                continue
            U = (D - a - ap) / D
            Th = b / D
            w = a / ap
            # scaled values (equation 10 constants from Appendix B sheet:
            # U: min 0, max 0.52; w: min 1, max 1.77; Th: min 0.14, max 0.68)
            Us = U / 0.52
            ws = (w - 1.0) / 0.77
            Ths = (Th - 0.14) / 0.54
            tot = Us + ws + Ths
            # Worksheet percent columns: Q = U% (serpenticone), R = Th%
            # (sphaerocone), S = w% (oxycone). Note the R script's percent
            # matrix orders columns (U, w, Th).
            out.append({
                "excel_row": r,
                "block": block,
                "plate": row.get("B", ""), "specimen_no": row.get("C", ""),
                "genus": (row.get("D") or "").strip(),
                "species": (row.get("E") or "").strip(),
                "D_mm": D, "d_mm": d, "a_mm": a, "a_prime_mm": ap, "b_mm": b,
                "U": round(U, 12), "Th": round(Th, 12), "w": round(w, 12),
                "U_scaled": round(Us, 12), "Th_scaled": round(Ths, 12),
                "w_scaled": round(ws, 12),
                "serpenticone_pct_from_U": round(Us / tot, 12) if tot else "",
                "sphaerocone_pct_from_Th": round(Ths / tot, 12) if tot else "",
                "oxycone_pct_from_w": round(ws / tot, 12) if tot else "",
                # cached values in the workbook, for arithmetic verification only
                "sheet_U": row.get("K", ""), "sheet_Th": row.get("L", ""),
                "sheet_w": row.get("M", ""),
                "sheet_serpenticone_pct": row.get("Q", ""),
                "sheet_sphaerocone_pct": row.get("R", ""),
                "sheet_oxycone_pct": row.get("S", ""),
            })
    return out


def summarize(rows, key):
    groups = OrderedDict()
    for r in rows:
        groups.setdefault(r[key], []).append(r)
    summary = []
    for g, rs in groups.items():
        genera = Counter((r["genus"] or "").strip() for r in rs)
        summary.append({
            "slice": g, "n_specimens": len(rs), "n_genera": len(genera),
            "top_genus": genera.most_common(1)[0][0] if genera else "",
            "top_genus_n": genera.most_common(1)[0][1] if genera else 0,
            "top_genus_share": round(genera.most_common(1)[0][1] / len(rs), 4) if rs else "",
            "estimable_ge30_and_ge5_genera": int(len(rs) >= 30 and len(genera) >= 5),
        })
    return summary


def main():
    sheets = load_xlsx(XLSX)
    A = parse_appendix_a(sheets)
    D = parse_appendix_d(sheets)

    # arithmetic verification: recompute U, Th, w, percents from raw measures and
    # compare with workbook cached values
    max_err = {"U": 0.0, "Th": 0.0, "w": 0.0, "pct": 0.0}
    for r in D:
        for k, col in [("U", "sheet_U"), ("Th", "sheet_Th"), ("w", "sheet_w")]:
            cached = fnum(r[col])
            if cached is None:
                continue
            max_err[k] = max(max_err[k], abs(r[k] - cached))
        for k, col in [("serpenticone_pct_from_U", "sheet_serpenticone_pct"),
                       ("sphaerocone_pct_from_Th", "sheet_sphaerocone_pct"),
                       ("oxycone_pct_from_w", "sheet_oxycone_pct")]:
            cached = fnum(r[col])
            if cached is None:
                continue
            max_err["pct"] = max(max_err["pct"], abs(r[k] - cached))

    write_csv(
        os.path.join(G0, "westermann_appendixA_measurements.csv"),
        ["excel_row", "stage", "region_country", "monograph", "plate",
         "specimen_no", "genus", "species", "d_mm", "e_mm", "a_mm",
         "a_prime_mm", "a_double_prime_mm", "b_mm", "eq1_(d-a)/d",
         "eq2_UD/D", "eq3_(e-a')/e", "eq6_a/a''", "eq7_(d/e)^2", "eq8_(a/a')^2"],
        A)
    write_csv(
        os.path.join(G0, "westermann_appendixD_example_datasets.csv"),
        list(D[0].keys()), D)

    sumA = summarize(A, "stage")
    sumD = summarize(D, "block")
    summary = []
    for s in sumA:
        s2 = {"dataset": "Appendix A (monographs)", **s}
        summary.append(s2)
    for s in sumD:
        s2 = {"dataset": "Sheet D examples", **s}
        summary.append(s2)
    write_csv(
        os.path.join(G0, "westermann_slice_summary.csv"),
        ["dataset", "slice", "n_specimens", "n_genera", "top_genus",
         "top_genus_n", "top_genus_share", "estimable_ge30_and_ge5_genera"],
        summary)

    print(f"Appendix A specimens: {len(A)}  genera: {len(set(r['genus'] for r in A))}")
    print(f"Sheet D specimens: {len(D)}  genera: {len(set(r['genus'] for r in D))}")
    print("recompute max abs error vs workbook:", max_err)
    print("\nSheet D blocks (frozen rule: n>=30 AND genera>=5):")
    for s in sumD:
        print(f"  {s['slice']:<60} n={s['n_specimens']:>3}  genera={s['n_genera']:>2}  "
              f"top={s['top_genus']} {s['top_genus_n']}  estimable={bool(s['estimable_ge30_and_ge5_genera'])}")
    print("\nAppendix A stages passing the rule:")
    passed = [s for s in sumA if s["estimable_ge30_and_ge5_genera"]]
    print("  none" if not passed else passed)


if __name__ == "__main__":
    main()
