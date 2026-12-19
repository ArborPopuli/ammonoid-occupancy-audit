#!/usr/bin/env python3
"""Reproduce the PBDB slice table in notes/g0_search_quartz.md section 3.

Key fact: the working query is base_name=Ammonoidea. Using taxon_name=Ammonoidea
matches only the subclass node itself and returns 548 occurrences for all of
time (and 45 for Toarcian-Aalenian), which is wrong for this purpose.

PBDB data are CC-BY-4.0; cite the underlying primary references in any output.

Two traps this script exists to avoid:
  1. Use base_name=Ammonoidea, NOT taxon_name=Ammonoidea (the latter matches
     only the subclass node: 548 occurrences for all of time).
  2. Bound by ABSOLUTE AGE, not interval=... . PBDB's interval filter is
     overlap-based and leaks Pliensbachian collections into a Toarcian query.
     PBDB stage limits used here: Toarcian base 184.2 Ma, Aalenian top 170.3 Ma.
  3. The returned interval labels are HIERARCHICALLY NESTED
     (Toarcian > Early/Middle/Late > subzones), so summing estimable labels
     overcounts. Only the subzone level is reported as a slice count.

Usage:
  scripts/g0_pbdb_slices.py            # print slice table
  scripts/g0_pbdb_slices.py --save DIR # also write the slice table to CSV
"""
import collections
import csv
import json
import os
import sys
import urllib.parse
import urllib.request

API = "https://paleobiodb.org/data1.2/occs/list.json"
MAX_MA, MIN_MA = "184.2", "170.3"


def fetch(**params):
    params.setdefault("vocab", "pbdb")
    params.setdefault("limit", "all")
    url = API + "?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={"User-Agent": "g0-search/1.0"})
    with urllib.request.urlopen(req, timeout=300) as r:
        payload = json.load(r)
    # PBDB returns a header record first
    return [x for x in payload["records"] if x.get("occurrence_no") != "occ:0"
            and "record_type" in x and x["record_type"] == "occ"]


# Mutually exclusive stratigraphic levels; only the finest is a valid slice count.
LEVELS = {
    "stage": ["Toarcian", "Aalenian"],
    "series": ["Early Toarcian", "Middle Toarcian", "Late Toarcian",
               "Early Aalenian", "Middle Aalenian", "Late Aalenian"],
    "subzone": ["Tenuicostatum", "Falciferum", "Bifrons", "Variabilis",
                "Thouarsense", "Levesquei", "Opalinum", "Murchisonae",
                "Concavum", "Scissum", "Kanense", "Carlottense", "Planulata",
                "Hillebrandti"],
}
IN_WINDOW = set().union(*LEVELS.values())


def main():
    save = None
    if "--save" in sys.argv:
        save = sys.argv[sys.argv.index("--save") + 1]
        os.makedirs(save, exist_ok=True)

    recs = fetch(base_name="Ammonoidea", max_ma=MAX_MA, min_ma=MIN_MA,
                 show="loc,strat,abund,time,ref,lith")
    print(f"occurrence records in {MAX_MA}-{MIN_MA} Ma: {len(recs)}")
    outside = collections.Counter(r.get("early_interval", "") for r in recs
                                  if r.get("early_interval", "") not in IN_WINDOW)
    dropped = sum(outside.values())
    if dropped:
        print(f"dropping {dropped} out-of-window records: {dict(outside)}")
    recs = [r for r in recs if r.get("early_interval", "") in IN_WINDOW]

    by = collections.defaultdict(lambda: {
        "spp": set(), "gen": set(), "coll": set(), "occ": 0,
        "form": set(), "cc": set()})
    for r in recs:
        d = by[r.get("early_interval", "")]
        d["occ"] += 1
        name = r.get("accepted_name") or r.get("identified_name") or ""
        d["spp"].add(name)
        d["gen"].add(name.split()[0])
        d["coll"].add(r.get("collection_no"))
        if r.get("formation"):
            d["form"].add(r["formation"])
        if r.get("cc"):
            d["cc"].add(r["cc"])

    rows = []
    for k, v in by.items():
        rows.append({
            "interval": k,
            "occurrences": v["occ"],
            "species": len(v["spp"]),
            "genera": len(v["gen"]),
            "collections": len(v["coll"]),
            "formations": len(v["form"]),
            "countries": len(v["cc"]),
            "estimable_ge30spp_ge5genus": int(len(v["spp"]) >= 30 and len(v["gen"]) >= 5),
        })
    rows.sort(key=lambda r: -r["species"])

    print(f"\n{'interval':22s} {'occ':>5} {'spp':>5} {'gen':>4} {'coll':>5} "
          f"{'form':>5} {'ctry':>5}  pass?")
    for r in rows:
        print(f"{r['interval']:22s} {r['occurrences']:5d} {r['species']:5d} "
              f"{r['genera']:4d} {r['collections']:5d} {r['formations']:5d} "
              f"{r['countries']:5d}  {'YES' if r['estimable_ge30spp_ge5genus'] else ''}")
    print(f"unique collections: {len({r.get('collection_no') for r in recs})}")

    est = {r["interval"] for r in rows if r["estimable_ge30spp_ge5genus"]}
    print("\nestimable labels are NESTED - non-nested counts per level:")
    for level, keys in LEVELS.items():
        present = [k for k in keys if any(r["interval"] == k for r in rows)]
        e = [k for k in present if k in est]
        print(f"  {level:8s}: {len(e)} estimable of {len(present)} present")
    finest = LEVELS["subzone"]
    n = len([k for k in finest if k in est])
    print(f"\nINDEPENDENT estimable slices (subzone, mutually exclusive): {n}")

    if save:
        with open(os.path.join(save, "pbdb_ammonoidea_toarcian_aalenian.csv"),
                  "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        print(f"saved slice table under {save}")


if __name__ == "__main__":
    main()
