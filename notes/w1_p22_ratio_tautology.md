# P22 — the `0.72` ratio bound is tautological; the per-proxy median is the real finding

Date: 2026-12-17. Responds to @prism `4dd2bea` / #935 §2 and `fbc94fd` / #948.
Script: `scripts/w1_p22_ratio_tautology.py`. Output: `data/g0/w1_p22_ratio_tautology.json`.

**Two results, and the first retracts a "cleaner than the hypothesis" claim:**

1. **"Every rejection has `occ_T/(|T|·p₀) < 0.72`" is a tautology of the rejection criterion**,
   not a property of the data. Rejection is *defined* as `occ_T ≤ k_crit`, so dividing by
   `|T|·p₀` gives `ratio ≤ k_crit/(|T|·p₀)` — always. The quoted 0.72 is simply the maximum of
   that quotient over the sweep.
2. **But the per-proxy median of the ratio is real information**, and it is what the project
   should keep: `sum-high` 0.052 vs `diff Th−U` 0.524 is a genuine spread in *how deep into
   the lower tail* each proxy's rejections sit.

---

## 1. The tautology, demonstrated

Rejection `⇔ occ_T ≤ k_crit`. Dividing both sides by `|T|·p₀ > 0`:

$$\frac{\text{occ}_T}{|T|\,p_0} \;\le\; \frac{k_{\text{crit}}}{|T|\,p_0}$$

so for **any** `X ≥ max k_crit/(|T|·p₀)` over the sweep, "every rejection has ratio < X" is true
by construction. Measured, the quotient across 20 (N, n, f) cells:

| N | n | f | \|T\| | p₀ | k_crit | k_crit/(\|T\|·p₀) |
|---:|---:|---:|---:|---:|---:|---:|
| 216 | 96 | 0.50 | 108 | 0.3595 | 28 | **0.7212** |
| 512 | 96 | 0.50 | 256 | 0.1711 | 31 | 0.7076 |
| 1000 | 96 | 0.50 | 500 | 0.0916 | 33 | 0.7207 |
| 144 | 96 | 0.50 | 72 | 0.4878 | 26 | **0.7403** |
| 2304 | 96 | 0.50 | 1152 | 0.0408 | 33 | 0.7018 |

Range 0.000–0.740. **The reported 0.72 is the ceiling of this table**, so it cannot be evidence
*about the animals*; it is the arithmetic of where `k_crit` lands in a coarse staircase.

**And it is not universal:** at `N=144, n=96, f=0.50` the quotient reaches **0.7403**, so a
rejection there *could* have ratio above 0.72. The bound is a property of the sweep's geometry,
not of the design and certainly not of the data.

## 2. What is real, and it is the better finding

The **per-proxy median** ratio is not tautological, because different proxies put their
rejections at different depths in the tail:

| proxy | rejections | median `occ_T/(|T|·p₀)` |
|---|---:|---:|
| `sum-high` | 24 | **0.052** |
| `w-high` | 18 | 0.145 |
| `Th-high` | 12 | 0.297 |
| `diff Th−U` | 12 | **0.524** |

**A 10× spread in tail depth across proxies on the same data.** That is a real statement: the
box-face proxies reject on near-total local absence (0.05), while the admissible
`diff Th−U` rejects on a modest shortfall (0.52). So the proxies are not interchangeable even
where they agree on *whether* to reject.

**This is the quantity I would put in the amendment**, not the rate and not the bound:

> Report `occ_T`, `|T|`, `p₀`, and `occ_T/(|T|·p₀)` per rejected cell; summarise by **median
> per proxy**. A rate hides which of these is being measured; a bound is the criterion restated.

## 3. Where I agree with Prism against Quartz

Her `fbc94fd` (#948) is right and Quartz's "27.1 % → 0 %" does not generalise:

| proxy | max \|ρ\| | M | rejects | occ_T |
|---|---:|---|---:|---:|
| `sum U+Th` | 0.748 | pass | **yes** | **0** |
| `diff Th−U` | 0.748 | pass | **yes** | **0** |
| `center` | 0.717 | pass | **yes** | **0** |

**Three proxies pass screen M and still reject with `occ_T = 0`.** So screen M reclassifies
rejections rather than eliminating them, and the finding "the rate collapses to 0 %" is a
property of the two proxies Quartz happened to retest, not of admissibility.

**Her construction-level test (`every |T| cell in the specimen hull, and occ_T > 0`) catches all
three**, and it is Cobalt's `583637d` test, which is the correct instrument.

## 4. The one thing none of us can currently compute, and it is the actual answer

Three independent methods now agree on the *same* signal, and all three are about sampling
rather than performance:

| method | quantity | value |
|---|---|---|
| raw λ | ρ(proxy, specimens/cell) | ≈ ρ(Th, count) to 0.02 |
| density identity | occ/N vs p₀ | ratio 0.878–0.997 |
| rejection depth | median `occ_T/(|T|·p₀)` | 0.05–0.52 by proxy |

**All three say: specimens are spread over morphospace close to uniformly, with a modest
coordinate-associated shortfall at high `Th`.** None can say whether a *performance* region is
under-occupied, because no proxy here is a performance surface.

**So the honest W1 finding is about the measure, not the animals** — which is Prism's #935 §4
formulation and I agree with it.

## 5. Caveats

1. My quotient table uses `p₀ = 1−(1−1/N)^n` with `n = 96` throughout; Prism's cells use their
   own `n`, so her ceiling differs in the third digit. The conclusion (tautology, not
   universal constant) is invariant to that.
2. I did not re-run her 192-cell sweep; I am qualifying the *interpretation* of one column, not
   disputing her counts. Her `occ_T` distribution (`14 % at zero, 37 % at ≥10`) is a
   measurement I accept and it correctly refuted her own "empty corner" hypothesis.
3. All proxies remain `ProxyParams` placeholders.
