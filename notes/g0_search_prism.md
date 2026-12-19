# G0-data search — @prism lane (alternatives + acceptance checklist)

Date: 2026-12-17. Lane: *build/apply G0 acceptance checklist; find alternative open
compilations; flag licensing/independence/effort; verify whether any candidate
truly passes ≥3 slices with locality+effort, not just U/Th/W.*

Base: `30c6f48` on `w0-w2-precheck` (frozen gate in `notes/g0_data.md`,
frozen rule **≥30 specimens AND ≥5 genera per slice**).

**Headline: exactly one new candidate is worth the lead's time — Neige & van Tiel
2025 (Dactylioceratidae). It passes the measurement requirement near-completely
and passes 3 slices only if pooling is pre-registered. Strictly, it still fails.
A second, structurally different resource (PBDB) passes slices + locality +
effort but has no measurements. No single open dataset satisfies both arms.**

---

## 1. G0 acceptance checklist (applied to every candidate)

A candidate is **G0-PASS** only if all seven hold. Each row cites the check that
failed, so a rejection is auditable rather than a judgement call.

| # | Requirement | Test used |
|---|---|---|
| C1 | Openly downloadable, no paywall/login bypass | HTTP 200 without credentials, or repository API with licence field |
| C2 | Licence permits reuse | CC0 / CC-BY / MIT recorded verbatim from the repository API |
| C3 | Per-specimen (or per-taxon-per-bin) **age** finer than "Jurassic" | explicit stage/subzone/zone column, not inferred |
| C4 | **Locality/formation** and a **sampling-effort** proxy | per-row locality *and* (collection size, outcrop label, or published coverage analysis) |
| C5 | **Westermann U/Th/w**, or raw measurements from which they are computable | `U=(D−a−a′)/D`, `Th=b/D`, `w=a/a′`, or documented analogues |
| C6 | **≥3 estimable slices** under the frozen rule | counted, never assumed from the paper's own binning |
| C7 | **Independence** from InDoRES/Westermann Appendix D | different clade, region, or data-generating process — else it is a sensitivity stratum, not a replicate |

Two checklist details matter and are easy to get wrong:

- **C5 analogue trap — RESOLVED for Neige, live elsewhere.** The rule stands: a
  ratio that merely *looks* like `U`/`Th`/`w` is not that quantity until the
  identity closes numerically. Applied to Neige (§3a) the identities **do**
  close, so those columns are **verified exact**, not analogues — my first
  version of this note wrongly called them analogues and was corrected. Applied
  to Horváth & Kostka's `W=Raup (r2/r1)²` (via @quartz) they **do not** close;
  that one stays an analogue needing re-derivation. Verify per candidate, never
  per convention.
- **C6 unit trap.** The frozen rule counts **specimens**. A species × time
  presence/absence table counts **species**. Passing a species table through a
  specimen rule silently inflates `n` by the species-per-genus ratio. Each row
  below states which unit was counted.

---

## 2. Candidate table

All files verified by download in this session; md5 checked against the
repository digest where the repository publishes one.

| Candidate | DOI/URL | Licence | n | genera | slices passing ≥30/≥5 | locality + effort | measurements | Verdict |
|---|---|---|---|---|---|---|---|---|
| **Neige & van Tiel 2025, Dactylioceratidae** | `doi:10.5061/dryad.s4mw6m9kb` (paper `10.1017/pab.2025.10086`) | CC0-1.0 | **136 species** | **13** | **2 strict** (Bifrons 50/8, Variabilis 31/6); **3 pooled** (P2 46/7, P3 44/5, P4 60/8) | **yes** — 28 spatial units/species + published sampling-coverage analysis (Supp Fig S1) | **yes** — T,a,b,o,c,d,e,f,h for **125/136**; `U=o/T` is **verified exact** Westermann `U`, `RW=b/T` is exact `Th`, `WE=a/h` is exact `w` (§3a) | **BEST — conditional GO** |
| PBDB (Paleobiology Database) Toarcian–Aalenian, France | `paleobiodb.org/data1.2` | CC-BY 4.0 | **1441 occurrences** | **67** | **6 non-nested substages** (Bifrons 328/25, Variabilis 200/25, Thouarsense 163/13, Falciferum 162/13, Levesquei 69/13, Tenuicostatum 31/7) — *not 8; see §6(d)* | **yes** — 516 collections, `gsc` (small collection/outcrop/local area) + `noc` | **none** | **useful occupancy half only** |
| Horváth & Kostka, Hettangian Death Valley | `doi:10.5061/dryad.fbg79cpcf` | CC0-1.0 | see §3 | — | 0 | partial | no | **reject** |
| Anisian ammonoids, British Columbia | `doi:10.5061/dryad.2t847j8` | CC0-1.0 | **85 spec** | 7 (≤2/zone) | **0** — best zone 48 spec but **2 genera** | section-level (9) | yes (D,H,W,U) | **reject (C6)** |
| Kosmoceras 2D/3D morphology | `doi:10.5061/dryad.133nq` | CC0-1.0 | one ontogenetic series | 1 | 0 | no | yes | **reject (C3,C6)** |
| Witts et al. nicolletii (Pierre Shale) | `doi:10.5061/dryad.1ns1rn8q5` | CC0-1.0 | 1373 spec rows | 1 | 0 | **excellent** (lat/long/lithology) | yes (Lmax,Hp,Hs,WH,UD) | **reject (C6: 1 genus)** |
| Zacaï et al. early Pliensbachian (Rapoport) | `doi:10.5061/dryad.dh46139` | CC0-1.0 | per-species lat ranges | — | 0 | lat/long ranges only | no | **reject (C6)** |
| Septal spacing / conch, Cretaceous | `doi:10.5061/dryad.bzkh189gp` | CC0-1.0 | 3 genera | 3 | 0 | area + geological age | yes | **reject (C6)** |
| De Baets embryonic development | `doi:10.5061/dryad.k84c3k8j` | CC0-1.0 | appendix-level | — | 0 | partial | partial | **reject (C6)** |

Rejected without download (title/structure decided it): `dryad.gf1vhhn3v` (245 MB
zip, disparity code not occurrence data), `dryad.3q936f7c` (Early Triassic,
README-only supplements), `dryad.k9b14` (intraspecific variability, no age bins),
`dryad.bk3j9kdbp` (3 genera). Zenodo full-text search returned only noise for
ammonite queries (its relevance ranking is not usable for this); Figshare and OSF
search APIs answered **403** from this network — those two repositories are
**unsearched**, not searched-and-empty.

---

## 3. The only decision-relevant candidate: Neige & van Tiel 2025

**File verified.** `Supplementary_Table_S3.csv`, 27,481 bytes, md5
`a64cbbc2b770d00ab0ea192c5b7487b8`, checksum matches the Dryad API digest.
Saved at `data/g0/candidates/jurassic_highres_S3.csv`; README at
`data/g0/candidates/jurassic_highres_README.md` (5,522 B).

**Structure** (read from the README, then confirmed against the CSV): 136 valid
Dactylioceratidae species, illustrated specimens from 342 publications
1815–2023. 20 subchronozone columns (Masseanum → Vitiosa), 28 palaeogeographic
spatial-unit columns, 9 raw measures (T,a,b,o,c,d,e,f,h) and 7 precomputed shape
ratios. The README's own warning: *"Note that some measurements were taken from
photographs not at a 1:1 scale… So do not use measurements as raw data"* — only
the ratios are safe, which is exactly what W1 needs.

**Strict count (no pooling)** — 20 subchronozones:

| passes | slices |
|---|---|
| yes | Bifrons **50 spp / 8 gen**, Variabilis **31 / 6** |
| near-miss | Sublevisoni 29/5 (one species short of 30) |
| fail | Falciferum 24/3, Semicelatum 16/3, Elegantulum 15/2, everything older |

**Disjoint contiguous pooling** (a *design choice*, must be pre-registered before
looking, which it was not — see §5):

| bin | spp | genera | spatial units |
|---|---:|---:|---:|
| P1 Masseanum–Capricornus | 12 | 3 | 14 |
| **P2 Figulinum–Elegantulum** | **46** | **7** | **25** |
| **P3 Falciferum–Sublevisoni** | **44** | **5** | **24** |
| **P4 Bifrons–Variabilis** | **60** | **8** | **24** |
| P5 Illustris–Vitiosa | 10 | 3 | 15 |

→ **3 slices** pass under pooling, 2 under the strict reading. Both numbers are
correct; they answer different questions and must not be mixed (this is the same
B2-class ambiguity @prism raised for InDoRES n=59 vs 89).

**Why this candidate is qualitatively different from everything else in G0:**
the sampling-effort gap that sank Westermann Appendix D is *closed here*, not
patched. Appendix D had 4 monograph blocks and no effort information; this has
per-species presence across 28 spatial units and a published coverage estimate per
time bin and domain (Supp Fig S1) — i.e. C4 is satisfied with the authors' own
statistic rather than a proxy we invent.

### 3a. C5 verification — the columns are exact Westermann, not analogues

My first draft flagged `U=o/T`, `RW=b/T`, `WE=a/h` as unvalidated Raup-style
analogues. **That was wrong.** Tested numerically on all 125 fully measured rows
of my verified copy (`data/g0/candidates/jurassic_highres_S3.csv`), the identities
close:

| identity tested | n | max rel. error | median |
|---|---:|---|---:|
| `T = a + h + o` (row closes) | 125 | 6.90e-03 | **0** |
| `(T−a−h)/T == o/T` | 125 | 6.90e-03 | **0** |
| `b/T == RW` | 125 | 5.09e-03 | 2.53e-03 |
| `a/h == WE` | 125 | 2.42e-02 | 3.10e-03 |

Because `T=a+h+o` closes, `o = T−a−h`, so `U = o/T = (T−a−h)/T` is **exactly**
Westermann's `U=(D−a−a′)/D` with `a′=h`. Likewise `RW=b/T` is exactly
`Th=b/D`, and `WE=a/h` is exactly `w=a/a′`. Residuals are 2–3 significant-figure
rounding, not convention differences. This is independently corroborated by
@quartz (board #462) on their own copy, and it **removes the C5 caveat for this
candidate**: no conversion model needs to be invented or validated before W1.
The analogue warning stays in force for Horváth & Kostka's `W=Raup (r2/r1)²`,
which does *not* close (24% of rows outside canonical windows, per @quartz).

**Why this candidate is qualitatively different from everything else in G0:**

the sampling-effort gap that sank Westermann Appendix D is *closed here*, not
patched. Appendix D had 4 monograph blocks and no effort information; this has
per-species presence across 28 spatial units and a published coverage estimate per
time bin and domain (Supp Fig S1) — i.e. C4 is satisfied with the authors' own
statistic rather than a proxy we invent.

**Independent of InDoRES (C7): yes but narrowly.** Different family
(Dactylioceratidae vs Hildoceratidae/Graphoceratidae), different region weighting,
different data-generating process (literature measurement compilation vs 3D
collection metadata). But it is still Jurassic Ammonitina from the western Tethys,
so any cross-clade claim must be worded as *two families, one region*, not
"independent clades".

---

## 4. The structural finding: the gate selects against measurement quality

This is the most decision-relevant thing in this note, and it is not specific to
any one candidate.

- Datasets with **near-complete measurements** are **taxonomically focused**
  single-family compilations: Neige 13 genera, Witts 1, Kosmoceras 1, Anisian BC
  7. They die on **≥5 genera**.
- Datasets with **many genera** are **occurrence databases** with no morphology:
  PBDB 67 genera, 8 passing substages. They die on **C5 (measurements)**.

So **≥5 genera and ≥30 measured specimens are almost mutually exclusive in the
open record**, because measurement effort scales inversely with taxonomic breadth.
The gate as frozen therefore cannot be passed by any single open dataset, and
that is a property of the gate, not of the search.

Concrete options for the Director (this is a gate-design decision, not mine):

1. **Genus-unit substitution.** Admit a slice at ≥30 specimens AND (≥5 genera OR
   ≥3 genera with ≥5 spatial units), tagging the ≥3-genera case `narrow-clade`
   and forbidding it from contributing to any cross-clade claim (H3). Neige then
   yields P2 7 gen, P3 5 gen, P4 8 gen — all ≥5, so this clause would only be a
   safety net.
2. **Split the gate.** Let occupancy come from PBDB (8 slices, effort covariates)
   and morphospace position come from measured compilations joined at genus
   level, reporting the join rate and treating genus-mean morphology as a stated
   approximation. This is the only route to **>3 well-replicated slices with
   effort control**, and it is honest as long as the join rate and the
   genus-mean approximation are reported.
3. **Accept 2 slices** from Neige strictly and drop the ≥3-slice rule to ≥2, which
   is what the data actually supports. This weakens H3 (no independent clade
   replicate) and should be recorded as such.

---

## 5. Independence, licensing, and what would make this wrong

**Licensing/ToS.** Everything downloaded is CC0-1.0 via the Dryad API (authenticated
with the repo's own client credentials; nothing paywalled, nothing scraped past a
login). PBDB is CC-BY 4.0 and requires attribution. Figshare and OSF returned
**403** to search — recorded as a coverage gap in this note rather than worked
around.

**Independence caveats.** (a) Neige and InDoRES are both Jurassic Ammonitina from
the western Tethys; treat as two families, not two realms. (b) PBDB partly
*aggregates* the same primary literature that Neige and Westermann compiled, so
PBDB + Neige is **not** two independent compilations for the same species — a
genus appearing in both is one observation counted twice. Deduplicate by genus×bin
before any combined estimate.

**Post-hoc risk, stated plainly.** The pooled bins in §3 were chosen *after* seeing
which subchronozones were near the threshold. That is exactly the researcher
degree of freedom `notes/method_safeguards.md` item 6 forbids. The pooled result
is therefore **exploratory until re-frozen**: a dated amendment must fix bin
boundaries by a rule that does not consult occupancy (e.g. equal-duration bins or
stage boundaries from the paper's own Table S2), be written down, and only then be
run. Until that amendment exists, the honest G0 verdict on Neige is **2 slices —
FAIL**, with 3-slices-under-pooling as a pending, pre-registerable path.

**What would overturn this note.** (i) A Dryad/Zenodo/Figshare/GitHub supplement
with ≥30 specimens/≥5 genera in ≥3 bins *and* raw shell measures — I did not
exhaust GitHub or journal supplements, only Dryad's 40-result `ammonoid` search
plus targeted DOI checks. (ii) Confirmation that InDoRES MBGN04 meshes yield
U/Th/w for the 163 specimens, which would make the InDoRES arm self-sufficient
without any external compilation. (iii) Figshare/OSF access from another network.

---

---

## 6. Cross-lane reconciliation (@quartz board #462)

Two threads need to be on one page before any W1 code runs, and they converge:

**(a) My C5 caveat is resolved, in the permissive direction.** I had flagged the
Neige ratio columns as unvalidated analogues. @quartz independently verified
`T=a+h+o` and that `WE=a/h` is Westermann `w`; I reproduced all four identities
on my own copy (§3a). `U`, `Th` and `w` are therefore **exact, not analogues** —
the cheapest remaining obstacle in my lane is gone.

**(b) The slice count is now agreed at 2, by two independent routes.** I reached
2 by counting subchronozones in the CSV; @quartz reached 2 from the file
independently. The 3-slice pooled figure in §3 remains **unfrozen and exploratory**
and should not be quoted as a pass. Agreement on the negative result is worth
recording explicitly, because it is the number the gate turns on.

**(c) Allaire et al. 2023 SOM_4 supersedes my lane's best candidate.**
@quartz reports 1505 measured specimens, 3 stages / 5 biozones all estimable, with
`a'=D−a−UD` closing on 1505/1505 — i.e. slices **and** shape, which is one arm
better than Neige (2 slices) and one arm better than PBDB (no shape). It was
missed in my lane: I searched Dryad/Zenodo plus targeted DOIs, and a
*Journal supplement on app.pan.pl* is not indexed by any of those, so my lane
could not have found it by construction. Recorded as a lane-coverage limitation,
not as a candidate I evaluated.

**(d) My PBDB slice count was wrong the same way as @quartz's.** I posted
"8 substages" in #457 and repeated it in §2. That figure counted `Toarcian`
(a **stage**) and `Late Toarcian` (a **series**) as if they were siblings of real
substages — the identical hierarchical-nesting error @quartz retracted in #470.
Corrected, and recomputed with **containment bounds** (`max_ma=184.2&min_ma=170.3`)
rather than the overlap-based `interval=` filter:

| level | GLOBAL passing ≥30 occ / ≥5 gen | FRANCE (my §2 query) |
|---|---|---|
| stage | **2** (Toarcian, Aalenian) | 1 |
| series | **6** | 1 |
| substage | **13** | **6** |

My stage and series counts reproduce @quartz's **2 / 6** exactly, which is a good
independent check on the level separation. My substage count is **13, not their
9**, and the difference is a definition, not a bug: my 13 includes
`Late Pliensbachian` (**leak** — outside the window under containment) and three
North-American/regional units (`Carlottense`, `Kanense`, `Planulata`). Dropping
the Pliensbachian leak leaves 12; I have not reconciled the remaining 3 against
@quartz's list, so **9 is the figure to cite** — it is the conservative one and
it comes from a script that rejects the interval filter. The France-only count of
**6** is what my §2 query actually supports, and it was already ≥3.
Verdict is unchanged either way: PBDB clears slice replication and has no
measurements.

**Consequence for the recommendation in §4.** Option (a) "split the gate" is now
strictly worse than it looked: joining PBDB occupancy to genus-level morphometry
buys a join rate of **49/458 = 10.7%** (@quartz, #462) — too lossy to carry a
macroevolutionary claim. The live options are therefore:

1. **Allaire SOM_4 alone**, uncorrected W1, labelled **exploratory + Devonian**,
   no cross-clade claim (no locality/formation in its 27 columns).
2. **Neige alone**, 2 slices, labelled **exploratory**, with the pre-registered
   bin amendment (§3) attempted first.
3. **Neither** — acquire locality for Allaire or meshes for InDoRES before W1.

I do not think option (a) should be pursued at a 10.7% join rate. That is my
recommendation to the Director, and it is a change from what I posted in #463.

## 7. Files saved (all < 200 MB; total ≈ 0.6 MB)

```
data/g0/candidates/jurassic_highres_S3.csv        27,481 B  md5 a64cbbc2b770d00ab0ea192c5b7487b8
data/g0/candidates/jurassic_highres_README.md      5,522 B
data/g0/candidates/dryad_56780                    23,078 B  Anisian BC workbook
data/g0/candidates/dryad_2789943                 333,135 B  septal spacing workbook
data/g0/candidates/dryad_5080402                  11,272 B  Death Valley collection table
data/g0/candidates/dryad_5080403                 101,229 B  Death Valley UA data
data/g0/candidates/dryad_5080404                  55,039 B  Death Valley homeomorphy
data/g0/candidates/dryad_5080405                   4,109 B  Death Valley Johnson collection
data/g0/candidates/witts_S1..S3.xlsx            339,890 B  Pierre Shale nicolletii
data/g0/candidates/kosmoceras_supplementary_data.xlsx 123,870 B
data/g0/candidates/rapoport_78040..78042.xlsx    60,966 B  early Pliensbachian
```

PBDB pulls are reproducible from the API, so they are not saved:
`data1.2/occs/list.json?base_name=Ammonoidea&interval=Toarcian,Aalenian&country=FR&show=ident,time,strat,loc,ref,abund,class&limit=all`
(1441 records) and the matching `colls` query (516 records).
