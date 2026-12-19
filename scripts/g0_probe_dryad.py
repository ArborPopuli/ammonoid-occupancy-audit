#!/usr/bin/env python3
"""Probe Dryad datasets for G0-data candidacy (manifest, license, sizes).

Read-only by default: lists metadata and file manifests, downloads nothing.
Uses the authenticated Dryad API via scripts/dryad_api.py (credentials outside
the repo).

Note on the Dryad API: `/datasets/<doi>` does NOT contain a `version_id` field.
The current version id must be read from `_links["stash:version"]["href"]`;
using the dataset id there silently returns the file list of a *different*
version (an earlier probe in this repo hit exactly that and reported filenames
belonging to other papers). Always take the version id from the link.

Usage:
  scripts/g0_probe_dryad.py KEY [KEY ...] [--json OUT.json]
  scripts/g0_probe_dryad.py --search "QUERY"
  scripts/g0_probe_dryad.py KEY --download DIR [--file-substr S]
"""
import json
import os
import sys
import urllib.error
import urllib.parse

import dryad_api


def _version_id(dataset):
    """Version id for the *current* version; never the dataset id."""
    href = dataset["_links"]["stash:version"]["href"]
    return href.rstrip("/").split("/")[-1]


def dataset(key):
    doi = key if key.startswith("doi:") else f"doi:10.5061/dryad.{key}"
    enc = urllib.parse.quote(doi, safe="")
    return json.loads(dryad_api.api_get(f"/datasets/{enc}"))


def files_of(ds, per_page=200):
    vid = _version_id(ds)
    raw = json.loads(dryad_api.api_get(f"/versions/{vid}/files?per_page={per_page}"))
    out = []
    for f in raw.get("_embedded", {}).get("stash:files", []):
        fid = f["_links"]["self"]["href"].rstrip("/").split("/")[-1]
        out.append({
            "id": fid,
            "path": f.get("path"),
            "size": f.get("size"),
            "mime": f.get("mimeType"),
            "digest_md5": f.get("digest"),
            "description": (f.get("description") or "")[:400],
        })
    return vid, out


def probe(key):
    ds = dataset(key)
    vid, fl = files_of(ds)
    return {
        "key": key,
        "doi": ds.get("identifier"),
        "title": ds.get("title"),
        "version": ds.get("versionNumber"),
        "version_id": vid,
        "storageSize": ds.get("storageSize"),
        "license": ds.get("license"),
        "authors": [a.get("lastName") for a in (ds.get("authors") or [])][:10],
        "relatedWorks": [
            {"type": r.get("identifierType"), "id": r.get("identifier")}
            for r in (ds.get("relatedWorks") or [])
        ][:3],
        "usageNotes": (ds.get("usageNotes") or "")[:2000],
        "abstract": (ds.get("abstract") or "")[:2000],
        "files": fl,
    }


def cmd_search(query, per_page=40):
    p = f"/search?q={urllib.parse.quote(query)}&per_page={per_page}"
    d = json.loads(dryad_api.api_get(p))
    print(f"### {query!r} total={d.get('total')}")
    for h in d.get("_embedded", {}).get("stash:datasets", []):
        print("  ", (h.get("identifier") or "").replace("doi:10.5061/dryad.", ""),
              "|", (h.get("title") or "")[:100])


def main():
    args = sys.argv[1:]
    out = None
    dl_dir = None
    substr = None
    if "--json" in args:
        i = args.index("--json")
        out = args[i + 1]
        args = args[:i] + args[i + 2:]
    if "--download" in args:
        i = args.index("--download")
        dl_dir = args[i + 1]
        args = args[:i] + args[i + 2:]
    if "--file-substr" in args:
        i = args.index("--file-substr")
        substr = args[i + 1]
        args = args[:i] + args[i + 2:]
    if args and args[0] == "--search":
        cmd_search(" ".join(args[1:]))
        return

    res = []
    for key in args:
        try:
            r = probe(key)
        except urllib.error.HTTPError as e:
            print(f"== {key} HTTP {e.code}")
            res.append({"key": key, "error": e.code})
            continue
        print(f"== {key} v{r['version']} (vid {r['version_id']}) {r['storageSize']} "
              f"lic={r['license']} files={len(r['files'])}")
        print(f"   {r['title']}")
        for f in r["files"]:
            print(f"   - id={f['id']:<8} {f['size']:>10} {str(f['mime'])[:46]:<46} {f['path']}")
        if dl_dir:
            os.makedirs(dl_dir, exist_ok=True)
            for f in r["files"]:
                if substr and substr.lower() not in f["path"].lower():
                    continue
                dest = os.path.join(dl_dir, os.path.basename(f["path"]).replace(" ", "_"))
                print(f"   downloading {f['id']} -> {dest}")
                dryad_api.api_get(f"/files/{f['id']}/download", dest=dest)
                print(f"     bytes={os.path.getsize(dest)}")
        res.append(r)
    if out:
        with open(out, "w") as fh:
            json.dump(res, fh, indent=1)
        print("wrote", out)


if __name__ == "__main__":
    main()
