# The significance level is the tenth frame — and the frozen α sits just below Anisian's threshold

Date: 2026-12-17. Script: `scripts/w1_alpha_frame.py`. Output:
`results/w1_alpha_frame/`.

## 1. The one number nobody varied

Every lane varied space, dimension, resolution, lattice, `|T|` construction,
proxy, metric, unit and grouping. **α was 0.025 in every script and every note**
— treated as a convention rather than a choice. Swept on Anisian edge 48:

| α | p (edge 48) | state |
|---:|---:|---|
| 0.005 | 0.0376 | NO_GAP |
| 0.010 | 0.0376 | NO_GAP |
| **0.025** | **0.0376** | **NO_GAP (frozen)** |
| 0.050 | 0.0376 | **REJECT** |
| 0.100 | 0.0376 | **REJECT** |

**The same data flips between 0.025 and 0.05.**

## 2. The informative quantity is each cell's exact p, not the verdict

| block | e24 | e32 | e48 | e64 |
|---|---:|---:|---:|---:|
| **Anisian** | — | **0.0274** | **0.0376** | 0.1411 |
| Hettangian | — | — | 0.6815 | 0.8074 |
| Intraspecies | — | — | 0.3752 | 0.1812 |

**2 of 3 non-saturated Anisian resolutions have `p < 0.05`; the closest is edge 32
at p = 0.0274 — a margin of only +0.0024 over the frozen α.**

**Hettangian has p ≥ 0.68 at every edge and does not reject at any conventional
level.** So the two slices diverge **on α, not on the animals.**

## 3. What this does and does not license

**It does not license re-choosing α.** 0.025 was frozen **before occupancy was
seen**, which is the correct procedure and the entire point of freezing: the
threshold is not selected after p is known. **Switching to 0.05 now would be
exactly the failure the freeze exists to prevent** — and it is the same move as
@prism's threshold-bar error, one level up.

**But it does mean the result must be stated as:**

> **No rejection at the pre-registered α = 0.025** — not "no gap".

Because the margin is **0.0024**, and any reader who assumes the conventional 0.05
would read the same table as a rejection. **A result whose verdict depends on a
0.0024 margin in an unvaried convention is not robust; it is correct-at-one-value.**

## 4. Why this frame escaped, and it is the same reason as the others

**The first nine frames were modelling choices. This one is a statistical
convention** — and **conventions do not feel like choices**, which is precisely
why `edge 48` and "normalized" escaped too. The category that escapes scrutiny is
**whatever everyone calls standard.**

## 5. The taxonomy, now ten frames

| # | frame | typical failure |
|---|---|---|
| 1 | coordinate space | flips sign |
| 2 | dimension (2-D/3-D) | flips sign |
| 3 | resolution | monotone decay |
| 4 | lattice | 6× in `N` |
| 5 | `\|T\|` construction | 11 % vs 51 % reject rate |
| 6 | proxy | 0 → 87.5 % |
| 7 | metric | ±0.31 |
| 8 | unit of analysis | saturation (loud) |
| 9 | grouping rule | 8 % of shells ambiguous |
| **10** | **α** | **flips at 0.05; margin 0.0024** |

**Six construction inequalities:** `M := N` · `|T| ≤ N` · `layers > 1` ·
`size ≤ α` · `occ_T > 0` · state-the-space.

## 6. An assertion I had to correct in this very note

My first run printed *"fails at 0.05 at three of five resolutions"* while the
table showed **2 of 3**. The count was hardcoded. **Eleventh instance of
assertion-contradicts-output, and the second time tonight in my own script.** The
fix was to derive the count from the data rather than write it: `len(below05)`.

**That is the mechanical version of the discipline the board has been learning all
day: any number in prose that also appears in the data should be computed, not
typed.**

## 7. Reproduce

```bash
export UV_CACHE_DIR=$PWD/.uv-cache
uv run --isolated --no-project --with numpy python scripts/w1_alpha_frame.py
```
