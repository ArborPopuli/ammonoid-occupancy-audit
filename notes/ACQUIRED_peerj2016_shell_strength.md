# ACQUIRED — a peer-reviewed shell-strength paper reached via Europe PMC (2026-12-19)

**Problem:** two hosts that hold the last missing primary sources were unreachable
even with the VPN on (Cloudflare WARP, UDP tunnel):
`hss-opus.ub.ruhr-uni-bochum.de` (Lemanis 2016 Bochum dissertation, URN
`urn:nbn:de:hbz:294-49913`) and `par.nsf.gov` (Ritterbush & Hebdon 2023 accepted
manuscript, purl 10433508). Both still time out (code 000) after the VPN was
switched off again. `doi.org` → Cambridge returns 403 for the closed 2012 paper.

**What did work:** Europe PMC's REST API (reachable), which has PeerJ in PMC.

## The find: PeerJ 2016, open access, full text obtained

**Lemanis, R., Zachow, S., Hoffmann, R. & Weiss, I. 2016** — "Comparative cephalopod
shell strength and the role of septum morphology on stress distribution", *PeerJ*
4:e2434, doi:10.7717/peerj.2434, PMC5028744. **(Author corrected 2026-12-19 after
Mira read the XML: I had written "Ye et al." — wrong.)** Full text XML saved at `refs/peerj2016_shell_strength.xml`
(plain text at `refs/text/peerj2016_shell_strength.txt`).

This is a **peer-reviewed** source, not a conference abstract, and it is directly
about shell strength — i.e. the F2 denominator.

### Numeric content worth having (all quoted from the XML, not remembered)

| quantity | value | note |
|---|---|---|
| nacre Young's modulus | **50 GPa** | "isotropic material properties of mollusk nacre: a Young's modulus of 50 GPa and a Poisson's ratio of 0.29 (Hewitt, 1996; Daniel et al. …)" |
| Poisson's ratio | **0.29** | same sentence — **differs from Lemanis's 70 GPa / 0.30** |
| FEA load | **8 MPa** (= ~785 m depth) | plus 2/4/6 MPa for *N. pompilius* |
| tensile strength used | **130 MPa** | "Nautilus nacre has a theoretical tensile strength of about 130 MPa (Westermann & Ward, 1980)" — this is where the proxy comes from |
| implosion depth, *N. pompilius* | **4–6 MPa** (~390–590 m) | **FEA inference, not a measurement** — the paper says "assuming the values of tension from the FEA are accurate (an incorrect assumption but one used here for illustrative purposes)". What *was* measured is the cage-sink ceiling in Westermann & Ward 1980: 730–900 m ≈ 7.3–9 MPa. |
| septal strength index (SSI) | `δ/R × 1000`, Table 3: 13.5–52.8 → depth approximations 406–1585 m | **the paper says the SSI "failed to produce consistent results"** and "varied greatly with the choice of region" — an explicit warning against exactly this kind of index |

### Why this matters for us, and what it does not do

1. **It changes the material constants we have been using.** Lemanis 2020's FEA
   used E = 70 GPa, ν = 0.30; this peer-reviewed paper uses **E = 50 GPa, ν = 0.29**
   for the *same* material. That is a 70/50 = 1.4× difference in E — the buckling
   column (p_cr ∝ E) moves by 1.4× accordingly, and it **broadens the E band Mira
   already reported** (50–95 GPa from Lemanis's nanoindentation range) with an
   independent published value at its lower end. **The F2 tables should quote the
   E band as 50–95 GPa and name both sources.**
2. **It independently confirms the 130 MPa figure and its provenance** ("Westermann
   & Ward 1980" theoretical, not measured) — i.e. the proxy status Mira flagged is
   confirmed by a second peer-reviewed source.
3. **It gives an inferred (FEA) implosion range for *Nautilus*: 4–6 MPa**, and a measured cage-sink ceiling of 730–900 m (7.3–9 MPa) from Westermann & Ward 1980. That is a
   calibration point for the buckling column: our long-cylinder p_cr at t/D = 0.027
   is 3.18 MPa — the same order as the inferred 4–6 MPa (and 2.3× below the measured
   7.3–9 MPa), which is the first
   empirical consistency check this project has had for the buckling column.
4. **It is a caution, not just a number**: the paper explicitly reports that the
   septal strength index (thickness/curvature) gave inconsistent results depending
   on where the radius of curvature was measured. Any future attempt to use
   thickness/curvature indices should carry that warning.

### What it does **not** give

- **No per-specimen shell-wall thickness table** for ammonites (it measures
  *Nautilus* and *Spirula* septa, and CAD models of *Cadoceras* are FEA meshes with
  an assumed thickness).
- **No direct tensile test** on ammonite nacre — still none anywhere.
- No new occurrence-locality or effort data (G0 unaffected).

## Still unreachable (recorded so nobody repeats the attempt blindly)

| target | why it matters | status |
|---|---|---|
| Lemanis 2016 Bochum dissertation (URN nbn:de:hbz:294-49913) | may hold thickness/septal geometry tables | **host unreachable from this network, VPN or not** |
| par.nsf.gov purl 10433508 (Ritterbush & Hebdon 2023 accepted MS) | text already held in `notes/ritterbush2023_nsfpar_fulltext.md` | host unreachable |
| Ritterbush & Bottjer 2012, doi:10.1666/10027.1 | cited; PDF absent | **closed access** (Semantic Scholar status CLOSED), Cambridge 403 |
| Hebdon 2022 ICB supplement | — | **does not exist** (previously verified, 0 hits in full text) |

## Reproduce the fetch

```sh
curl -s "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC5028744/fullTextXML" \
  -o refs/peerj2016_shell_strength.xml
```
