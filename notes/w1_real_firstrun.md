# W1 real-data first run — and the estimator bug it exposed

Date: 2026-12-17. Script: `scripts/w1_real_occupancy.py` (new) on top of the
frozen estimator `scripts/w1_occupancy.py` (lane @prism, imported unchanged
except for one bug fix below). Outputs: `results/w1_real/`.

**Verdict: no real slice is estimable. All 5 pass the data gate (>=30 specimens,
>=5 genera) and all 5 fail the statistical gate, at every resolution tested.**
That is a property of the data, not of the landing.

## 1. Why this run exists

`notes/LANE_w1_synthetic.md` built and validated the frozen estimator but stated
plainly that it "has no data path" — it had only ever been run against synthetic
landscapes with known truth. The G0 sweep meanwhile produced real specimen-level
Westermann tables with estimable slices. Nobody had connected them. That
connection is this lane.

## 2. A real bug, found immediately

The first real run returned **N = 0 feasible cells on every slice**, at
resolutions 12 through 80. That is not a data property — it was a bug in
`_inside_convex()`:

```python
# BEFORE (wrong)
sign = 0.0
for i in range(n):
    ...
    if sign == 0.0 and np.any(np.abs(cr) > 1e-12):
        sign = float(np.sign(cr[np.argmax(np.abs(cr))]))   # <- from a QUERY point
```

The winding sign was inferred from whichever **query point** had the largest
|cross product|. That only works when at least one query point is inside the
hull. When the observed morphospace is a narrow band and the grid is coarse,
**every** query point lies outside, all of them agree on a spuriously flipped
sign, and the mask returns all-False — silently reporting "0 feasible cells"
instead of "this hull is not resolved".

The synthetic validation could never catch this: all three synthetic landscapes
fill the simplex, so interior query points always exist.

**Fix:** take the winding sign from the polygon's own signed area.
`scripts/w1_occupancy.py` now does that, and `--selftest` gained 3 regression
assertions (all-outside queries, clockwise hull, cw/ccw agreement).
After the fix, Anisian went from 0 → 19 feasible cells at res 12.

> **_This is why the synthetic lane's "validated" status was not sufficient._**
> The headless test suite was internally consistent and still wrong on the first
> real input. Validation on synthetic data cannot certify a geometry routine
> whose failure mode is triggered by the shape of real data.

## 3. The scientific result

All counting is on the null-calibrated excess (frozen design §4), appointed
resolution 12, 300 null draws, seed 20261217.

| slice | source | n | genera | N | \|T\| | n/N | estimable | reasons |
|---|---|---:|---:|---:|---:|---:|---|---|
| Givetian | Allaire 2023 | 600 | 31 | 20 | 2 | 30.0 | **no** | saturation + \|T\|<10 |
| Eifelian | Allaire 2023 | 665 | 21 | 18 | 0 | 36.9 | **no** | saturation + \|T\|<10 |
| Emsian | Allaire 2023 | 240 | 14 | 13 | 3 | 18.5 | **no** | saturation + \|T\|<10 |
| Anisian | App. D | 96 | 56 | 19 | 0 | 5.1 | **no** | saturation + \|T\|<10 |
| Hettangian | App. D | 42 | 21 | 5 | 0 | 8.4 | **no** | saturation + \|T\|<10 |

Dropped by the frozen data rule: Intraspecies Hettangian (33 specimens, 2
genera), Macellari 1986 (6, 1).

**The mechanism is not a resolution artifact.** Sweeping resolutions 12/16/24/32
(6 and 8 are already known-unusable from the synthetic lane), no slice becomes
estimable at any resolution:

| slice | r12 | r16 | r24 | r32 |
|---|---|---|---|---|
| Anisian | no N=19 | no N=33 | no N=70 | no N=121 |
| Hettangian | no N=5 | no N=10 | no N=24 | no N=39 |
| Givetian | no N=20 | no N=33 | no N=78 | no N=133 |
| Eifelian | no N=18 | no N=32 | no N=70 | no N=123 |
| Emsian | no N=13 | no N=23 | no N=51 | no N=90 |

N grows with resolution but n/N stays above 1 for Givetian/Eifelian/Emsian and
|T| stays under 10 everywhere, because **the observed morphospace occupies only
2–13% of the simplex**:

| slice | hull area | % of simplex | expected cells at res 12 |
|---|---:|---:|---:|
| Anisian | 0.0502 | 11.6% | 16.7 |
| Hettangian | 0.0171 | 4.0% | 5.7 |
| Intraspecies Het. | 0.0091 | 2.1% | 3.0 |
| Givetian | 0.0569 | 13.1% | 18.9 |
| Eifelian | 0.0513 | 11.8% | 17.1 |
| Emsian | 0.0380 | 8.8% | 12.7 |

Ammonoid shells occupy a thin filament of Westermann space, not a blob. A
144-cell grid over the full simplex therefore puts only ~6–19 cells inside the
observed hull, so a top-decile |T| has 0–3 cells in it. **The frozen W1 design's
"~144 cells, |T| ~ top decile" is arithmetically incompatible with the spatial
extent of real ammonoid morphospace.** That is a design-level finding, and it
would have been invisible without a real-data run.

## 4. Proxy sensitivity

The frozen W1 T rule is built from two deterministic proxies whose exact
coefficients are **not published in closed form** — Hebdon et al. 2022 J1/J2
could not be extracted from the local reference texts, so this run uses the
synthetic lane's `ProxyParams` placeholder.

7 coefficient configurations (drag-Th ×2/×0.5, drag-w ×2, stab-Th ×2, stab-w ×2,
swapped) × 5 slices: **every slice returns INSUFFICIENT under all 7 configs**
(stable = 5/5). The verdict is proxy-insensitive *only because it never reaches
the proxy-dependent branch* — estimability fails first. **No O_top number here
is a performance result**, and none may be quoted as one.

## 5. What this changes

1. **The G0 gate is not the only thing blocking W1.** Even with the strongest
   available real data, the frozen estimator cannot resolve O_top. Relaxing
   G0-data (the amendment @prism and I both recommended) would not by itself
   make W1 runnable — it would produce an INSUFFICIENT verdict on real data.
2. **Concrete amendment needed, before any W1 claim:**
   - **(a) Anchored grid, not full-simplex grid.** Build the grid inside the
     observed hull (e.g. quantile bins per axis, or a hull-anchored triangular
     lattice) so cells are spent where specimens are. This preserves "no
     extrapolation" from §3 while making |T| ≥ 10 reachable.
   - **(b) Occupancy units.** With n/N >> 1 at specimen level, the unit must
     become genus or collection, not specimen (design §4 already anticipates
     genus units; this run shows it is not optional).
   - **(c) Method of moments instead of cell-hitting.** A cell-occupancy
     estimator saturates by construction when n >> N; a distance-based or
     kernel density excess against the null does not.
3. **Retire the res-6/8 sweep row entirely** (already `insufficient` in the
   synthetic lane) and report res 12/16 only, as that lane recommended.

## 6. Reproduce

```bash
export UV_CACHE_DIR=$PWD/.uv-cache
uv run --isolated --no-project --with numpy python scripts/w1_occupancy.py --selftest
uv run --isolated --no-project --with numpy python scripts/w1_real_occupancy.py --draws 300
```

Inputs are the verified tables from `notes/g0_search_quartz.md`; the Appendix D
copy is at `data/g0/westermann_appendixD_example_datasets.csv`.

## 7. Honest limits

- The proxies are placeholders; the T rule is not the frozen J1/J2.
- The grid is full-simplex, which §3 shows is the wrong choice for this data;
  the finding is *about* that choice and is not a fix for it.
- Only 2 source datasets with 5 estimable-by-count slices were available. A
  third clade would not change the geometry argument, which is about
  morphospace extent, not taxonomy.
- No CFD was run, and none is warranted: this is a W1 GO/NO-GO input, and the
  answer is NO-GO-on-estimability, distinct from the G0-data NO-GO.
