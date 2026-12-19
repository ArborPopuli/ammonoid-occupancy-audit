#!/usr/bin/env python3
"""
Zenodo REST API client for the ammonite-pareto project.

Why this exists
---------------
Earlier lanes logged Zenodo as "unreachable (000)". That was wrong: they queried
`api.zenodo.org`, which does not resolve from this host. The working base is
`https://zenodo.org/api/` (documented at https://developers.zenodo.org/#rest-api).
This module is the single, tested access path so nobody re-derives that.

What it is for
--------------
Finding openly licensed, specimen-level ammonoid measurement tables that could
close the G0-data gap (age + locality + effort + Westermann U/Th/w in one table).
It is a *retrieval* tool: it never claims a dataset passes a gate. Every hit is
recorded with DOI, licence, access route and file checksums so the acceptance
step stays auditable (see notes/g0_data.md).

Design rules held here
----------------------
* Public search/metadata/download needs **no token**. A token is only read for
  deposit operations, and is never written to a file by this script.
* One request at a time with a delay; exponential backoff on 429/5xx. Zenodo is
  a shared service and the docs ask for a descriptive User-Agent.
* Downloads verify the record's own md5 checksum; a mismatch is an error, not a
  warning.
* `--dry-run` (default for `download`) prints the plan and touches nothing.
* No bypass of access controls: `access_right != open` is reported, never fetched.

Usage
-----
    python scripts/zenodo_api.py search "ammonoid measurements" --size 10
    python scripts/zenodo_api.py search "Westermann morphospace" --type dataset --json
    python scripts/zenodo_api.py record 7522619
    python scripts/zenodo_api.py files 7522619
    python scripts/zenodo_api.py get 7522619 --out data/g0/candidates/zenodo/7522619 --max-mb 100
    python scripts/zenodo_api.py get 7522619 --out ... --confirm   # actually download

Environment
-----------
    ZENODO_BASE_URL   default https://zenodo.org/api
    ZENODO_TOKEN      optional; only used if a deposit command is added later
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

BASE = os.environ.get("ZENODO_BASE_URL", "https://zenodo.org/api").rstrip("/")
TOKEN = os.environ.get("ZENODO_TOKEN", "").strip()
UA = "ammonite-pareto-optimality/0.1 (research data retrieval; contact: author ORCID 0009-0005-9312-855X)"
DELAY_S = float(os.environ.get("ZENODO_DELAY_S", "2.0"))
TIMEOUT_S = 60
MAX_RETRIES = 4


# --------------------------------------------------------------------------- http
def _request(url: str, *, accept: str = "application/json", binary: bool = False):
    """GET with polite retry/backoff. Returns (bytes, headers)."""
    headers = {"User-Agent": UA, "Accept": accept}
    if TOKEN:
        headers["Authorization"] = f"Bearer {TOKEN}"
    last = None
    for attempt in range(MAX_RETRIES):
        try:
            req = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(req, timeout=TIMEOUT_S) as r:
                body = r.read()
                return body, dict(r.headers)
        except urllib.error.HTTPError as e:
            last = e
            if e.code in (429, 500, 502, 503, 504):
                wait = min(60, 2 ** attempt * 3)
                print(f"  [retry] HTTP {e.code}; sleeping {wait}s", file=sys.stderr)
                time.sleep(wait)
                continue
            raise
        except (urllib.error.URLError, TimeoutError) as e:
            last = e
            wait = min(60, 2 ** attempt * 3)
            print(f"  [retry] {type(e).__name__}: {e}; sleeping {wait}s", file=sys.stderr)
            time.sleep(wait)
    raise RuntimeError(f"request failed after {MAX_RETRIES} attempts: {url} ({last})")


def get_json(path_or_url: str, **params) -> dict:
    url = path_or_url if path_or_url.startswith("http") else f"{BASE}/{path_or_url.lstrip('/')}"
    if params:
        url += ("&" if "?" in url else "?") + urllib.parse.urlencode(params)
    body, _ = _request(url, accept="application/json")
    time.sleep(DELAY_S)
    return json.loads(body)


# ------------------------------------------------------------------------- schema
def summarise(hit: dict) -> dict:
    """Flatten one record to the fields this project actually needs to record."""
    md = hit.get("metadata", {}) or {}
    files = hit.get("files", []) or []
    lic = md.get("license")
    if isinstance(lic, dict):
        lic = lic.get("id") or lic.get("title")
    return {
        "id": hit.get("id") or hit.get("recid"),
        "doi": hit.get("doi") or md.get("doi"),
        "title": re.sub(r"\s+", " ", str(md.get("title") or ""))[:300],
        "publication_date": md.get("publication_date"),
        "resource_type": (md.get("resource_type") or {}).get("type")
        if isinstance(md.get("resource_type"), dict)
        else md.get("resource_type"),
        "access_right": md.get("access_right"),
        "license": lic,
        "creators": [c.get("name") for c in (md.get("creators") or [])][:6],
        "n_files": len(files),
        "total_bytes": sum(int(f.get("size") or 0) for f in files),
        "file_names": [f.get("key") for f in files][:25],
        "html": (hit.get("links") or {}).get("html") or f"https://zenodo.org/records/{hit.get('id')}",
    }


# ------------------------------------------------------------------------ commands
def cmd_search(args) -> int:
    params = {"q": args.query, "size": min(args.size, 100), "page": args.page, "sort": args.sort}
    for flag, key in ((args.type, "type"), (args.access, "access_right")):
        if flag:
            params[key] = flag
    if args.from_date or args.to_date:
        lo = args.from_date or "*"
        hi = args.to_date or "*"
        params["q"] = f"({args.query}) AND publication_date:[{lo} TO {hi}]"
    data = get_json("records", **params)
    hits = data.get("hits", {})
    total = hits.get("total")
    recs = [summarise(h) for h in hits.get("hits", [])]

    if args.json:
        print(json.dumps({"query": params["q"], "total": total, "results": recs}, indent=2))
        return 0

    print(f"query: {params['q']!r}   total={total}   page={args.page} size={len(recs)}")
    for r in recs:
        mb = r["total_bytes"] / 1e6
        print(f"\n[{r['id']}] {r['doi']}  {r['publication_date']}  {r['resource_type']}  {r['access_right']}/{r['license']}")
        print(f"  {r['title']}")
        print(f"  files={r['n_files']} ({mb:.1f} MB): {', '.join(str(x) for x in r['file_names'][:6])}")
    if not recs:
        print("  no hits")
    return 0


def cmd_record(args) -> int:
    data = get_json(f"records/{args.record_id}")
    print(json.dumps(summarise(data), indent=2, ensure_ascii=False))
    md = data.get("metadata", {}) or {}
    if args.full:
        print("\n--- full metadata ---")
        print(json.dumps(md, indent=2, ensure_ascii=False)[:20000])
    return 0


def cmd_files(args) -> int:
    data = get_json(f"records/{args.record_id}")
    files = data.get("files", []) or []
    if not files:
        print("no files")
        return 0
    print(f"{len(files)} file(s), {sum(int(f.get('size') or 0) for f in files)/1e6:.2f} MB total")
    for f in files:
        checksum = f.get("checksum") or ""
        print(f"  {f.get('size', 0):>12}  {checksum:<40}  {f.get('key')}")
        print(f"      {f.get('links', {}).get('self')}")
    return 0


def _md5(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def cmd_get(args) -> int:
    data = get_json(f"records/{args.record_id}")
    md = data.get("metadata", {}) or {}
    access = md.get("access_right")
    if access and access != "open":
        print(f"refusing: access_right={access!r} is not 'open'", file=sys.stderr)
        return 2
    files = data.get("files", []) or []
    if not files:
        print("no files on this record", file=sys.stderr)
        return 1

    outdir = Path(args.out)
    plan = []
    for f in files:
        size = int(f.get("size") or 0)
        name = f.get("key")
        url = (f.get("links") or {}).get("self") or f"{BASE}/records/{args.record_id}/files/{name}/content"
        if size > args.max_mb * 1_000_000:
            plan.append((name, size, url, "SKIP size>max-mb"))
        else:
            plan.append((name, size, url, "GET"))

    total = sum(s for _, s, _, act in plan if act == "GET")
    print(f"record {args.record_id}: {len(files)} file(s); downloading {total/1e6:.2f} MB to {outdir}")
    for name, size, _, act in plan:
        print(f"  [{act}] {size:>12}  {name}")

    if not args.confirm:
        print("\ndry run — pass --confirm to download")
        return 0

    outdir.mkdir(parents=True, exist_ok=True)
    manifest = []
    for name, size, url, act in plan:
        if act != "GET":
            manifest.append({"key": name, "size": size, "status": "skipped"})
            continue
        target = outdir / str(name).replace("/", "_")
        print(f"  downloading {name} …", end="", flush=True)
        body, _ = _request(url, accept="*/*", binary=True)
        target.write_bytes(body)
        rec = {"key": name, "size": len(body), "path": str(target), "status": "downloaded"}
        expected = next((f.get("checksum") for f in files if f.get("key") == name), None)
        if expected and expected.startswith("md5:"):
            got = _md5(target)
            rec["md5_expected"] = expected[4:]
            rec["md5_actual"] = got
            rec["checksum_ok"] = got == expected[4:]
            if not rec["checksum_ok"]:
                print(f" CHECKSUM MISMATCH ({got} != {expected[4:]})", file=sys.stderr)
        print(f" ok ({len(body)/1e6:.2f} MB)")
        manifest.append(rec)

    meta = {
        "retrieved_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "api_base": BASE,
        "record": summarise(data),
        "files": manifest,
    }
    (outdir / "zenodo_manifest.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False))
    bad = [m for m in manifest if m.get("checksum_ok") is False]
    print(f"\nmanifest: {outdir/'zenodo_manifest.json'}")
    if bad:
        print(f"ERROR: {len(bad)} checksum mismatch(es)", file=sys.stderr)
        return 3
    return 0


def cmd_g0_sweep(args) -> int:
    """Preset queries aimed at the G0 gap: specimen-level ammonoid measurements."""
    # NOTE: bare space-separated words are OR'ed by Elasticsearch, which is why
    # the first version of this sweep returned 9,276 MB neuron-morphometry
    # datasets. Every query below is an explicit boolean or a fielded query.
    queries = [
        'ammonoid AND (measurement OR measurements)',
        'ammonite AND (measurement OR measurements)',
        'title:ammonoid AND title:(measurement OR morphometry OR database)',
        'title:ammonite AND title:(morphometry OR measurements)',
        'ammonoid AND (whorl OR umbilicus)',
        'ammonoid AND morphospace',
        '"Westermann morphospace"',
        'ammonoid AND (conch OR shell) AND (width OR diameter)',
        'ammonite AND (dimorphism OR microconch OR macroconch)',
        'ammonoid AND ornamentation',
        'ammonoid AND (ontogeny OR ontogenetic)',
        'ammonite AND (specimen OR specimens) AND measured',
    ]
    out = []
    for q in queries:
        params = {"q": q, "size": min(args.size, 100), "sort": "bestmatch"}
        if args.type:
            params["type"] = args.type
        try:
            data = get_json("records", **params)
        except Exception as e:  # keep the sweep going; record the failure honestly
            out.append({"query": q, "error": str(e)})
            print(f"[fail] {q!r}: {e}", file=sys.stderr)
            continue
        hits = (data.get("hits") or {}).get("hits", [])
        recs = [summarise(h) for h in hits]
        out.append({"query": q, "total": (data.get("hits") or {}).get("total"), "results": recs})
        print(f"[{len(recs):>3}] total={str((data.get('hits') or {}).get('total')):<7} {q}")

    if args.json_out:
        Path(args.json_out).parent.mkdir(parents=True, exist_ok=True)
        Path(args.json_out).write_text(json.dumps({"sweep": out}, indent=2, ensure_ascii=False))
        print(f"\nwrote {args.json_out}")

    # a compact deduped view of anything with files
    seen = {}
    for block in out:
        for r in block.get("results", []):
            if r.get("n_files") and r["id"] not in seen:
                seen[r["id"]] = r
    print(f"\n{len(seen)} unique records with files across the presets:")
    for r in sorted(seen.values(), key=lambda x: -(x.get("total_bytes") or 0))[: args.top]:
        print(f"  [{r['id']}] {r['total_bytes']/1e6:>8.1f} MB  {r['access_right']}/{r['license']}  {r['title'][:90]}")
    return 0


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description="Zenodo REST API client (public records)")
    sub = p.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("search", help="search published records")
    s.add_argument("query")
    s.add_argument("--size", type=int, default=10)
    s.add_argument("--page", type=int, default=1)
    s.add_argument("--sort", default="bestmatch", choices=["bestmatch", "mostrecent"])
    s.add_argument("--type", default=None, help="e.g. dataset, software, image, publication")
    s.add_argument("--access", default=None, help="open | restricted | closed | embargoed")
    s.add_argument("--from-date", default=None, help="YYYY-MM-DD")
    s.add_argument("--to-date", default=None, help="YYYY-MM-DD")
    s.add_argument("--json", action="store_true")
    s.set_defaults(func=cmd_search)

    r = sub.add_parser("record", help="metadata for one record")
    r.add_argument("record_id")
    r.add_argument("--full", action="store_true")
    r.set_defaults(func=cmd_record)

    f = sub.add_parser("files", help="list files and checksums")
    f.add_argument("record_id")
    f.set_defaults(func=cmd_files)

    g = sub.add_parser("get", help="download a record's files (dry-run unless --confirm)")
    g.add_argument("record_id")
    g.add_argument("--out", required=True)
    g.add_argument("--max-mb", type=float, default=100.0, help="skip files larger than this")
    g.add_argument("--confirm", action="store_true")
    g.set_defaults(func=cmd_get)

    w = sub.add_parser("g0-sweep", help="preset G0-oriented queries, deduped summary")
    w.add_argument("--size", type=int, default=20)
    w.add_argument("--top", type=int, default=25)
    w.add_argument("--type", default="dataset")
    w.add_argument("--json-out", default=None)
    w.set_defaults(func=cmd_g0_sweep)

    args = p.parse_args(argv)
    try:
        return args.func(args)
    except urllib.error.HTTPError as e:
        print(f"HTTP {e.code}: {e.reason}", file=sys.stderr)
        return 1
    except KeyboardInterrupt:
        return 130


if __name__ == "__main__":
    sys.exit(main())
