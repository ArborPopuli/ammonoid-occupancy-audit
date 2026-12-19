#!/usr/bin/env python3
"""Night task P2 — Dataset S1 (187 Mesozoic ammonoid ornament measurements).

Waits for / reads the Zenodo zip
  data/g0/candidates/zenodo/15415736_ornament_dataset/Ammonoid_Ornamentation_SI_FINAL_V3.zip
extracts whatever table holds Dataset S1, inventories its columns, and computes the
ornament-coarseness distribution + its relation to the Westermann coordinates.

Design rules (from the night plan):
  * If the zip is not complete, exit code 2 and print the state. NEVER report numbers
    from a partial file.
  * Every column is printed before any number is used, so a reader can see what was
    actually read.
  * Descriptive only (n = 187 species). No inference; Spearman is reported as a
    descriptive rank correlation with an explicit n.

Run: python3 scripts/night_dataset_s1.py
"""
from __future__ import annotations

import json
import os
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
ZIP = (ROOT / "data/g0/candidates/zenodo/15415736_ornament_dataset/"
       "Ammonoid_Ornamentation_SI_FINAL_V3.zip")
OUT = ROOT / "results/night_dataset_s1"
EXPECTED_BYTES = 1_567_944_883


def zip_state():
    if not ZIP.exists():
        return "missing"
    size = ZIP.stat().st_size
    if size < EXPECTED_BYTES:
        return f"incomplete: {size/1e6:.1f} of {EXPECTED_BYTES/1e6:.1f} MB"
    try:
        z = zipfile.ZipFile(ZIP)
        return f"ok: {len(z.namelist())} entries"
    except zipfile.BadZipFile:
        return f"present but unreadable ({size/1e6:.1f} MB)"


def looks_like_s1(name: str) -> bool:
    n = name.lower()
    if n.endswith((".xlsx", ".xls", ".csv", ".tsv")) and "s1" in n:
        return True
    if "dataset" in n and n.endswith((".xlsx", ".xls", ".csv", ".tsv")):
        return True
    return False


def main():
    st = zip_state()
    print("zip state:", st)
    if not st.startswith("ok"):
        print("not ready — will not report numbers from an incomplete file")
        return 2

    z = zipfile.ZipFile(ZIP)
    names = z.namelist()
    print(f"{len(names)} entries in the zip")
    tables = [n for n in names if looks_like_s1(n)]
    print("candidate tables:", tables[:20])
    if not tables:
        # show all spreadsheet-like entries so the reason is visible
        anytab = [n for n in names if n.lower().endswith((".xlsx", ".xls", ".csv", ".tsv", ".txt"))]
        print("no Dataset S1-like table; spreadsheet-ish entries:", anytab[:30])
        return 3

    OUT.mkdir(parents=True, exist_ok=True)
    # extract the first candidate (and any other table whose name mentions 'orn' or 'dataset')
    picked = tables[0]
    target = OUT / os.path.basename(picked)
    with z.open(picked) as src, target.open("wb") as dst:
        dst.write(src.read())
    print("extracted:", picked, "->", target)

    # Read it with pandas (xlsx needs openpyxl; csv is fine)
    import pandas as pd
    if str(target).lower().endswith(".csv"):
        df = pd.read_csv(target)
    elif str(target).lower().endswith((".xlsx", ".xls")):
        xl = pd.ExcelFile(target)
        print("sheets:", xl.sheet_names)
        df = xl.parse(xl.sheet_names[0])
    else:
        print("unsupported table type:", target)
        return 4

    print("shape:", df.shape)
    print("columns:", list(df.columns))
    print("head:\n", df.head(3).to_string()[:1500])

    meta = {
        "source_zip": str(ZIP.relative_to(ROOT)),
        "picked_entry": picked,
        "shape": list(df.shape),
        "columns": [str(c) for c in df.columns],
        "head": df.head(3).astype(str).to_dict(orient="records"),
    }
    (OUT / "dataset_s1_meta.json").write_text(json.dumps(meta, indent=1)[:500000])
    print("wrote", OUT / "dataset_s1_meta.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
