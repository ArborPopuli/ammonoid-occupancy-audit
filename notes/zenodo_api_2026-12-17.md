# Zenodo API — configuration record and first sweep (2026-12-17)

**Why this file exists.** Three lanes logged Zenodo as `unreachable (000)` and one
sweep was abandoned because of it. That diagnosis was wrong, and it suppressed a
repository that turned out to hold two datasets we needed. This records the actual
working configuration, the evidence, and what the first proper sweep found.

## The real problem: wrong hostname, not a blocked network

| Host | Result |
|---|---|
| `api.zenodo.org` | **DNS does not resolve** (`Could not resolve host`, code 000) — this is what the lanes tested |
| `zenodo.org/api` | **HTTP 200**, ~13–19 s first response, then fast | 

The Zenodo docs give the base URL as `https://zenodo.org/api/`; `api.zenodo.org` is
not a current Zenodo endpoint. Nothing was bypassed and no proxy is involved.

## Working configuration

```
Base URL : https://zenodo.org/api
Auth     : none needed for search / record / file download (public records)
           optional ZENODO_TOKEN for deposit operations only — never written to disk
Client   : scripts/zenodo_api.py
Headers  : descriptive User-Agent; Accept: application/json
Pacing   : 2 s between calls (ZENODO_DELAY_S), exponential backoff on 429/5xx
```

Commands, all exercised against the live API on 2026-12-17:

```sh
python3 scripts/zenodo_api.py search "ammonoid AND (measurement OR measurements)" --size 10
python3 scripts/zenodo_api.py search "ammonoid" --type dataset --json
python3 scripts/zenodo_api.py record 15596786
python3 scripts/zenodo_api.py files  15596786
python3 scripts/zenodo_api.py get    4671097 --out data/g0/candidates/zenodo/4671097 --max-mb 5 --confirm
python3 scripts/zenodo_api.py g0-sweep --size 25 --top 22 --type dataset
```

`get` is a **dry run unless `--confirm`**; it refuses records whose
`access_right != open`, skips files above `--max-mb`, verifies each file against the
record's own `md5:` checksum, and writes a `zenodo_manifest.json` beside the files.

### Two API quirks that cost real time

1. **A bare multi-word query is OR'ed, not AND'ed.** `ammonoid shell measurements`
   returned 148,697 hits including mouse-brain neuron morphometry and a jet-engine
   dataset. Every query must use explicit boolean/fielded syntax
   (`ammonoid AND (measurement OR measurements)`, `title:"..."`). The `g0-sweep`
   preset is written that way for this reason.
2. **HTTP Range is not supported.** `Range: bytes=0-2047` on a large file returns
   **HTTP 500**, so a single file cannot be partially fetched — a 1.57 GB zip must be
   downloaded whole or not at all. Plan around `--max-mb`, don't stream slices.

## What the sweep found (33 unique records with files)

Fully verified by opening each workbook, not by reading titles.

### 1. The corrupted local PDF is recoverable — `10.5281/zenodo.15596786`

`refs/peterman2025_ornamentation_paleobiology.pdf` was a truncated 1-page file with no
EOF marker, so the display/ornament axis had **zero readable local support**
(`notes/LANE_claim_audit.md`). The Zenodo record publishes the SI as a **valid 4.1 MB
PDF** (md5 `f9365fb8…`), which parses cleanly and is now saved at
`refs/peterman2025_ornamentation_SI.pdf` with text at
`refs/text/peterman2025_ornamentation_SI.txt`.

It resolves the audit's open item and also names the data we were missing:
**Dataset S1 = ornamentation measurements for 187 Mesozoic ammonoid species**
(YPM/UMNH/UUIP/Treatise specimens) with `U`, `W`, `Th` expressed as percentages and
`AMP/Wh` amplitude + spacing, i.e. **Westermann coordinates and an ornament-coarseness
index in the same rows** — exactly the Display-axis proxy that H6/P4/P5 needed and that
`data/indores/metadata.csv` does not contain.

**Blocker:** Dataset S1 lives inside the 1.57 GB `Ammonoid_Ornamentation_SI_FINAL_V3.zip`
on record `10.5281/zenodo.15415736`, and Range is unsupported (HTTP 500). Getting 187
rows therefore costs a 1.57 GB download. That is a user decision, not a technical one —
the SI PDF was fetched instead because it is 4.1 MB and carries the legends + methods.

### 2. A published answer to our sampling problem — `10.5281/zenodo.22957954`

"Measured vs. recorded ammonoids" (Chakraborty 2026, CC0, 9.1 MB xlsx, six sheets;
`data/g0/candidates/zenodo/22957954_pbdb_measured/`) quantifies **exactly** the G0
failure mode: the share of ammonoid species with at least one measured specimen falls
from ~76 % (Permian) to ~28 % (Cretaceous), and the decline survives equal-occurrence
resampling. Heteromorphs are ~1.5 % measured.

Recomputed here from the workbook (not quoted from its README):

| Period | measured specimen records | species | genera |
|---|---:|---:|---:|
| Triassic | 6,419 | 1,501 | 566 |
| Jurassic | 4,332 | 1,090 | 395 |
| Cretaceous | 3,316 | 825 | 370 |
| Carboniferous | 2,588 | 631 | 217 |
| Permian | 2,486 | 841 | 218 |
| Devonian | 1,001 | 332 | 143 |

Totals: **20,272 measured specimen records, 5,316 species, 1,900 genera**;
`measurement_source` = table 14,390 / picture 2,640 / text 1,306.

Two consequences that matter for our design:

* It is **coverage metadata, not measurements** — the README says the values must be
  joined from PBDB on `specimen_no`. I re-tested that join: PBDB's
  `/data1.2/specs/list.csv?show=measure` returns the specimen rows but **no numeric
  measurement fields**, and there is **no measurements endpoint** (`measurements/list`,
  `specs/measure` → 404; `show=measure` is rejected as an invalid value). So this
  dataset strengthens the *effort/coverage* arm and still does not supply U/Th/w.
* Its per-period genera counts are a **sampling-effort baseline** we can use to
  interpret any future occupancy result — the "insufficient" verdicts in
  `notes/w1_real_firstrun.md` now have an independent, published explanation.

### 3. Re-verified near-misses (no change to the gate)

| Record | What it has | Why it still fails |
|---|---|---|
| `10.5061/dryad.bzkh189gp` (10407718) | 133 shell-morphology rows, Area + Geological age (Turonian/Albian/Campanian/Late Jurassic) | no `ww`/`uw`; cannot form U/Th/w |
| `10.5061/dryad.133nq` (5011159) | 213 Kosmoceras rows with `dm, wh, ww, uw` + derived WER | single genus → fails ≥5 genera |
| Walton & Korn `4937032` | 179 species, `CWI/UWI/WER` ontogenetic series, Stage | **2** stages pass ≥30 spp & ≥5 genera (Tournaisian 30/18, Viséan 52/20) — matches `notes/g0_search_cobalt.md`; **no locality column** |
| `10.5061/dryad.tk06g` (5013314) | "An ecomorphospace for the Ammonoidea", 79 species + 1,019 rows | species/source/conch-shape only, no U/Th/w |
| Intraspecific variability `5001913` | 663 rows, `dm/wh/ww/uw` + Locality + Level | **only 40 rows** yield a valid U/Th/w, no age column |

**Gate verdict unchanged: G0-data still FAILS.** The Zenodo sweep adds one recovered
literature source and one sampling-baseline dataset; it does not add a compilation with
shape + age + locality + effort together.

## Reproduction

```sh
export ZENODO_DELAY_S=1.5
python3 scripts/zenodo_api.py g0-sweep --size 25 --top 25 --type dataset \
  --json-out data/g0/candidates/zenodo_g0_sweep.json
```

Manifests with DOI, licence, access route and per-file md5 are written next to every
download under `data/g0/candidates/zenodo/<record_id>/zenodo_manifest.json`.
