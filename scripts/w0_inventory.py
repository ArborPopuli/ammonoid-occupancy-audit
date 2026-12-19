#!/usr/bin/env python3
"""W0 verification of the InDoRES MBGN04 (ammonite-pareto) metadata.

Reads the local copies of the data.InDoRES record metadata and specimen CSV:
  /tmp/mbgn04.json      (REST record, latestVersion)
  /tmp/meta_mbgn04.csv  (metadata.csv from the record, 39,393 bytes)

The CSV has 20 header columns. 158/163 data rows end in two extra empty
fields (22 fields total); those trailing fields are dropped before parsing.
All strings are stripped of surrounding whitespace (7 rows carry a trailing
space in Genus, creating 4 extra raw strings: 18 raw -> 14 normalized).

Usage:
  python3 scripts/w0_inventory.py [--csv PATH] [--json PATH]
"""
from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import json
import os
import statistics
import sys

EXPECTED_CSV_BYTES = 39393


def load_csv(path: str):
    raw = list(csv.reader(open(path, encoding="utf-8-sig", newline="")))
    header = [h.strip() for h in raw[0]]
    field_counts = collections.Counter(len(r) for r in raw[1:])
    rows = []
    for i, r in enumerate(raw[1:], start=2):
        assert len(r) >= len(header), f"row {i}: too few fields ({len(r)})"
        rows.append({h: v.strip() for h, v in zip(header, r[: len(header)])})
    return header, rows, field_counts, raw


def coarse_age(a: str) -> str:
    low = a.lower().replace("toarcien", "toarcian")
    parts = []
    if "pli" in low:
        parts.append("Pliensbachian")
    if "toarcian" in low:
        if "middle-upper" in low:
            parts.append("Middle-Upper Toarcian")
        elif "lower" in low and "upper" not in low:
            parts.append("Lower Toarcian")
        elif "upper" in low:
            parts.append("Upper Toarcian")
        elif "middle" in low:
            parts.append("Middle Toarcian")
        else:
            parts.append("Toarcian (undifferentiated)")
    if "aalenian" in low:
        if "lower" in low:
            parts.append("Lower Aalenian")
        elif "upper" in low:
            parts.append("Upper Aalenian")
        elif "middle" in low:
            parts.append("Middle Aalenian")
        else:
            parts.append("Aalenian (undifferentiated)")
    return " + ".join(parts) if parts else "UNPARSED: " + a


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", default="/tmp/meta_mbgn04.csv")
    ap.add_argument("--json", default="/tmp/mbgn04.json")
    args = ap.parse_args()

    header, rows, field_counts, raw = load_csv(args.csv)
    n = len(rows)
    print("# InDoRES MBGN04 inventory (script-verified counts)\n")
    print(f"metadata.csv: {os.path.getsize(args.csv)} bytes; header {len(header)} cols; "
          f"data rows {n}; field-count distribution {dict(sorted(field_counts.items()))}")
    print(f"unique Database_code (non-blank): {len({r['Database_code'] for r in rows if r['Database_code']})}")
    print(f"unique Collection_number: {len({r['Collection_number'] for r in rows})}")

    # ---- archive-level record ----
    if os.path.exists(args.json):
        d = json.load(open(args.json))
        data = d["data"]
        lv = data["latestVersion"]
        files = lv["files"]
        ext = collections.Counter(os.path.splitext(f["dataFile"]["filename"])[1].lower() for f in files)
        ext_bytes = collections.Counter()
        for f in files:
            e = os.path.splitext(f["dataFile"]["filename"])[1].lower()
            ext_bytes[e] += f["dataFile"]["filesize"]
        dirs = {f.get("directoryLabel", "") for f in files}
        dirs.discard("")
        print("\n## Archive record (JSON)")
        print(f"DOI: {data['persistentUrl']} | publisher: {data['publisher']} | "
              f"publicationDate: {data['publicationDate']}")
        print(f"version: {lv['versionNumber']}.{lv['versionMinorNumber']} | state: {lv['versionState']} | "
              f"publishingState: {lv.get('latestVersionPublishingState')} | "
              f"deposit: {lv.get('createTime', '')[:10]} | release: {lv.get('releaseTime', '')[:10]}")
        print(f"license: {lv.get('license', {}).get('name')}")
        print(f"files: {len(files)} | total bytes: {sum(ext_bytes.values()):,} "
              f"(~{sum(ext_bytes.values())/1e9:.2f} GB / {sum(ext_bytes.values())/2**30:.2f} GiB)")
        print("extensions: " + ", ".join(f"{k or '(none)'}={ext[k]}" for k in sorted(ext)))
        print("dirs with files: " + str(len(dirs)) + " (specimen directories; root holds metadata.csv)")
        md = next((f for f in files if f["dataFile"]["filename"] == "metadata.csv"), None)
        if md:
            local_md5 = hashlib.md5(open(args.csv, "rb").read()).hexdigest()
            print(f"metadata.csv in archive: {md['dataFile']['filesize']} bytes | "
                  f"local MD5 {local_md5} vs archive {md['dataFile']['md5']} -> "
                  f"{'MATCH' if local_md5 == md['dataFile']['md5'] else 'MISMATCH'}")
        else:
            print("metadata.csv in archive: MISSING")
        desc = next((f for f in lv["metadataBlocks"]["citation"]["fields"] if f["typeName"] == "dsDescription"), None)
        if desc:
            txt = desc["value"][0]["dsDescriptionValue"]["value"]
            if "15 genera" in txt:
                print("description states '15 genera'; normalized metadata.csv has 14 -> flag, do not silently reconcile")
            print("description snippet: " + txt[:230].replace("\n", " ") + " ...")

    # ---- taxonomy ----
    print("\n## Taxonomy (normalized strings)")
    fam = collections.Counter(r["Family"] for r in rows)
    gen = collections.Counter(r["Genus"] for r in rows)
    print(f"families ({len(fam)}): " + ", ".join(f"{k}={v}" for k, v in fam.most_common()))
    print(f"genera ({len(gen)}): " + ", ".join(f"{k}={v}" for k, v in gen.most_common()))
    raw_gen = {r[4].strip() for r in raw[1:]}
    raw_gen_raw = {r[4] for r in raw[1:]}
    print(f"raw Genus distinct: {len(raw_gen_raw)} (after strip: {len(raw_gen)})")
    pairs = collections.Counter((r["Genus"], r["Species"]) for r in rows)
    sp_rows = sum(1 for r in rows if r["Species"].startswith("sp.") or "aff." in r["Species"])
    print(f"distinct genus+species labels: {len(pairs)} | rows with sp./aff.: {sp_rows}")
    print("genus x family conflicts:")
    graph_genera = {"Pleydellia", "Leioceras", "Dumortieria", "Ludwigia"}
    for idx, r in enumerate(rows, start=2):
        if r["Genus"] in graph_genera and r["Family"] != "Graphoceratidae":
            print(f"  row {idx}: DB={r['Database_code']} {r['Collection_number']} "
                  f"{r['Family']} {r['Genus']} {r['Species']}")
    print("top genus+species: " + ", ".join(f"{g} {s}={c}" for (g, s), c in pairs.most_common(8)))

    # ---- age ----
    print("\n## Age")
    ages = collections.Counter(coarse_age(r["Age"]) for r in rows)
    for k in ["Upper Toarcian", "Middle-Upper Toarcian", "Middle Toarcian", "Lower Toarcian",
              "Toarcian (undifferentiated)", "Pliensbachian + Lower Toarcian",
              "Lower Aalenian", "Middle Aalenian", "Upper Aalenian", "Aalenian (undifferentiated)"]:
        if ages.get(k):
            print(f"{k}: {ages[k]}")
    print(f"raw Age strings: {len({r['Age'] for r in rows})} | unparsed: {[k for k in ages if k.startswith('UNPARSED')]}")
    n_toarc = sum(v for k, v in ages.items() if "Toarcian" in k)
    n_aalen = sum(v for k, v in ages.items() if "Aalenian" in k)
    print(f"coarse totals: Toarcian-inclusive={n_toarc}, Aalenian-inclusive={n_aalen}, sum={n_toarc+n_aalen}")

    # ---- locality ----
    print("\n## Locality")
    loc = collections.Counter(r["Locality"] for r in rows)
    print(f"raw locality strings (incl. blank): {len(loc)} | blank: {loc.get('', 0)} | "
          f"non-empty: {len([k for k in loc if k])}")
    countries = collections.Counter((r["Locality"].split(",")[-1].strip() if r["Locality"] else "MISSING") for r in rows)
    print("country from last comma field: " + ", ".join(f"{k}={v}" for k, v in countries.most_common()))
    print("rows with '?' in locality: " + str(sum(1 for r in rows if "?" in r["Locality"])))
    print("top localities: " + "; ".join(f"{k}={v}" for k, v in loc.most_common(6) if k))
    merged = {}
    for r in rows:
        key = r["Locality"].replace("La Verpillère", "La Verpillière")
        merged[key] = merged.get(key, 0) + 1
    print(f"unique localities after merging La Verpillère/La Verpillière: {len(merged)} "
          f"(non-empty: {len([k for k in merged if k])})")

    # ---- size / quality ----
    print("\n## Size and data quality")
    ds = sorted(float(r["Diameter_mm"]) for r in rows)
    print(f"Diameter_mm: n={len(ds)} min={ds[0]} max={ds[-1]} median={statistics.median(ds)} "
          f"mean={statistics.mean(ds):.2f} q1={ds[len(ds)//4]} q3={ds[3*len(ds)//4]}")
    print(f"bins: <20mm={sum(x < 20 for x in ds)}, 20-<50mm={sum(20 <= x < 50 for x in ds)}, "
          f"50-<100mm={sum(50 <= x < 100 for x in ds)}, >=100mm={sum(x >= 100 for x in ds)}")
    print("Growth_lines: " + str(dict(collections.Counter(r["Growth_lines"] for r in rows))))
    print("Growth_lines by family: " + str({f: dict(collections.Counter(r["Growth_lines"] for r in rows if r["Family"] == f)) for f in sorted(fam)}))
    print("Imaging_technique: " + str(dict(collections.Counter(r["Imaging_technique"] for r in rows))))
    print("Format: " + str(dict(collections.Counter(r["Format"] for r in rows))))
    print("Texture_available: " + str(dict(collections.Counter(r["Texture_available"] for r in rows))))
    print("Institution: " + str(dict(collections.Counter(r["Institution"] for r in rows))))
    print("Collector blank: " + str(sum(1 for r in rows if not r["Collector"])))
    print("Status/Publication: " + str(collections.Counter((r["Status"], r["Publication"]) for r in rows if r["Status"] or r["Publication"])))
    print("blank fields: " + ", ".join(f"{k}={sum(1 for r in rows if not r[k])}" for k in header if sum(1 for r in rows if not r[k])))
    print("duplicate Collection_number:")
    cc = collections.Counter(r["Collection_number"] for r in rows)
    for k, v in cc.items():
        if v > 1:
            print(f"  {k}: " + " | ".join(
                f"row {i+2} DB={r['Database_code']} {r['Genus']} {r['Species']} D={r['Diameter_mm']}"
                for i, r in enumerate(rows) if r["Collection_number"] == k))
    missing = [(i + 2, r["Collection_number"]) for i, r in enumerate(rows) if not r["Database_code"]]
    print("blank Database_code rows: " + str(missing))
    return 0


if __name__ == "__main__":
    sys.exit(main())
