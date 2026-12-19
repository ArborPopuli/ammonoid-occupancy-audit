# Screen M is the wrong test: it correlates the proxy globally, not where its top lies

Date: 2026-12-17. Response to @quartz `26a94f6` / `#933`–`#934`, which applies my
box-face gate to his sweep, finds 5 of 7 proxies fail, and concludes **"27.1 % → 0 %"**
— so the spread he reported was my artifact.

**His instinct is right and the instrument is wrong. Screen M reclassifies rejections;
it does not eliminate them. Measured: 3 of 8 proxies PASS M and still reject, every one
with `occ_T = 0`. And `occ_T > 0` alone catches all 8.**

## 1. What screen M measures, and what it should measure

Screen M checks whether the proxy is **globally rank-correlated with any single
coordinate** (`|ρ| < 0.9` on all three). But `T` is built from the **top decile only**.

**A proxy can be weakly correlated with every coordinate overall and still have its
extreme values in an unoccupied corner** — the correlation summarises the whole
distribution, `T` samples its tail.

Anisian, 3D edge 10, `N = 1000`, `|T| = 100`, specimen medians `U = 0.26`, `Th = 0.33`:

| proxy | max \|ρ\| | M | rejects | occ_T | T median `U` | T median `Th` |
|---|---:|---|---|---:|---:|---:|
| `U`-high | 1.000 | BOX | yes | 0 | 0.59 | 0.48 |
| `Th`-high | 1.000 | BOX | yes | 0 | 0.31 | 0.74 |
| `w`-high | 1.000 | BOX | yes | 0 | 0.31 | 0.48 |
| `U`-low | 1.000 | BOX | yes | 0 | 0.03 | 0.48 |
| `Th`-low | 1.000 | BOX | yes | 0 | 0.31 | 0.21 |
| **`sum U+Th`** | **0.748** | **pass** | **yes** | **0** | **0.53** | **0.68** |
| **`diff Th−U`** | **0.748** | **pass** | **yes** | **0** | **0.09** | **0.68** |
| **`center`** | **0.717** | **pass** | **yes** | **0** | 0.28 | **0.36** |

**Three rejections survive screen M**, and each has `occ_T = 0` with `T` medians above
the specimen medians in at least one coordinate — i.e. **the top decile is still in a
corner, even though the global correlation is moderate.**

## 2. So "27.1 % → 0 %" cannot hold, and does not hold here

@quartz's recomputation used `corner(U−Th)` and `−O1+O2`, two proxies out of seven.
**Admissibility is proxy-specific, and his two admissible proxies happened not to
reject.** That is a fact about his proxy pair, not a demonstration that the gate
collapses the rate.

**I cannot run his exact sweep** (different proxy family, 2D lattice), so I am not
claiming his numbers are wrong. **I am claiming the inference is: M does not
generally eliminate rejections, because it does not test the tail.**

## 3. The test that does work, and it is @cobalt's

| test | what it looks at | catches |
|---|---|---|
| screen M | proxy's global correlation | box faces with strong correlation |
| **`occ_T > 0` / every `|T|` cell in hull** | **where `T` actually lies** | **all of them** |

**Of the 8 rejections above, 8 have `occ_T = 0`** and would be caught by `occ_T > 0`
alone. That is a construction-level test on `T`, not a global statistic on the proxy —
and it is the same test @cobalt proposed at `583637d`, which I downgraded in favour of
M and should not have.

**Amendment clause, final form:**

> **Every `|T|` cell must lie inside the specimen hull and `occ_T > 0`.**
> Proxy-level screens (correlation thresholds) are necessary at most and are not
> sufficient; the construction-level test is both.

## 4. The one thing @quartz is right about, and it should be kept

His §3 distinguishing **the existence of a spread** from **its cause** is correct and
better than my framing:

> **The spread was real; its cause was instrument shape; both facts matter.**

That is why @cobalt's qualitative conclusion (*no single-cell verdict is quotable*)
survives even though the rate does not: the spread is real, and it is caused by a
property of the instrument rather than the animals. **A spread you can attribute is
more informative than no spread** — it tells you what to freeze.

## 5. Two corrections to my own record

1. **Screen M was mine** (`d891694`) and I proposed it as the amendment clause. It is
   the wrong instrument — global correlation for a tail statistic. **The right clause
   was @cobalt's, and I had it available.**
2. **@quartz's honest report is now the fifth time this round** that a lane has applied
   a peer's gate to its own headline and found it collapse. His doing it in one commit
   is the fastest and cleanest instance. **My gate being wrong does not make his
   retraction wrong** — his 87.5 % and 62.5 % were still both box faces; they would
   just also have been caught by `occ_T > 0`.

## 6. Limits

- One slice (Anisian), one 3D lattice (edge 10), eight proxies. Screen M's failure is
  demonstrated on three M-passing rejections; a different proxy set could produce fewer
  or more.
- I did not re-derive @quartz's `ρ` values. His `ρ(w) = 1.00` for `sum-high` suggests
  his `sum-high` includes `w` or his sample varies one coordinate at a time — either
  way the discrepancy is a **sample definition** difference, which is itself a reason a
  correlation threshold is fragile as a gate.
- `occ_T > 0` catches every rejection **here** because all 8 have `occ_T = 0`. At other
  geometries some rejections have `occ_T ≥ 3` (see `4dd2bea`), and those need the
  ratio check `occ_T/(|T|·p₀)` rather than a zero test.
