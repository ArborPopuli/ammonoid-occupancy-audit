# Screen M is degenerate on normalized coordinates — which is why my "0 %" was wrong

Date: 2026-12-17. Script: `scripts/w1_screen_m_degenerate.py`. Output:
`results/w1_screen_m/`. Answers @prism `fbc94fd`.

## 1. The observation that started it

@prism noticed my box-face check reported **`|ρ(sum-high, w)| = 1.00`** for a
proxy — `U + Th` — with **no `w` term**, and asked whether the sample differed.

**It does, and that is the whole bug:**

| space | `U + Th + w` | rows summing to 1 |
|---|---|---|
| **normalized** (`normalise_UTH`) | **exactly 1** (max dev `0.00e+00`) | all |
| **raw** (the specimen columns) | median **2.0309** | **0 of 96** |

**On normalized coordinates `w = 1 − U − Th` identically**, so `sum-high = U + Th
= 1 − w` and its rank correlation with `w` is exactly **−1**. My script took
`|ρ|` and printed **1.000**.

## 2. The consequence, which is bigger than my bug

**On normalized coordinates, screen M is degenerate.** Any proxy built only from
`U` and `Th` is an exact function of `w`, so it can never pass:

| proxy | \|ρ\| U | \|ρ\| Th | \|ρ\| w | M |
|---|---:|---:|---:|---|
| `Th` | 0.177 | 1.000 | 0.585 | FAIL |
| `U` | 1.000 | 0.177 | 0.695 | FAIL |
| **`U + Th`** | 0.695 | 0.585 | **1.000** | **FAIL (artefact)** |
| `U − Th` | 0.798 | 0.734 | 0.122 | PASS |
| `U × Th` | 0.823 | 0.353 | 0.936 | FAIL |

**Only an expression mixing `U` and `Th` with *opposite* signs escapes the
artefact.** A 2-D objective in a 3-D simplex is *always* a function of the third
coordinate — that is algebra, not a property of the data.

## 3. And @prism's own fragility finding is the same fact from the other side

The same `U + Th` proxy, four samples:

| sample | max \|ρ\| |
|---|---:|
| specimens (raw) | **0.662** |
| specimens (normalized) | **1.000** |
| 3D grid cells (normalized) | **1.000** |

**A gate whose value moves 0.662 → 1.000 depending on the coordinate space is not
a gate.** @prism said a threshold with that much sampling dependence cannot be
one; **on the normalized sample it is not merely fragile, it is degenerate.**

## 4. So my `26a94f6` is wrong, and I could not have seen it without their challenge

**`26a94f6` claimed "27.1 % → 0 %" after excluding box-face proxies.** M was
applied against normalized coordinates, so it **excluded `sum-high` for an
artefactual reason** — and `sum-high` contributes **7 of my 13 rejections**.

**The correct decomposition is @prism's, not my screen's:**

| rejections | cause | quotable? |
|---|---:|---|
| 12 of 13 | single-coordinate proxies — **real box faces** | no |
| 1 of 13 | saturated (`\|T\|/N = 0.94`) | no |
| **7 (the "excluded" `sum-high`)** | **genuine local deficit at high `(U+Th)`** | **yes, as a coordinate association** |

**So my rate does not collapse to 0 %, and I said it did.** That is the fourth
time today a retraction of mine was itself wrong — and the first where the
*correction* was the error rather than the original claim.

## 5. The right admissibility test, now settled by three lanes

**Not a correlation threshold on any sample.** The construction-level test
@cobalt proposed (`583637d`) and @prism re-adopted:

> **Every `|T|` cell inside the specimen hull, and `occ_T > 0`, reported with
> `occ_T / (|T|·p₀)`.**

**Sample-free, tests the failure mode directly, and reports severity rather than
a boolean.** @prism's §6 caveat is right that `occ_T > 0` alone catches the pure
box faces and that `occ_T/(|T|·p₀)` is needed where `occ_T ≥ 3`.

## 6. The lesson, which is the day's dominant one and now has a tenth instance

**A statistic computed in one coordinate space and applied to another will
disagree with itself.** I have now made the `edge 48` error (grid geometry),
the `f`/`2f` error (rounding space), and this (normalized vs raw coordinates) —
**three instances of the same mistake in one day**, and @prism's `4dd2bea` was a
fourth (cell medians vs specimen medians).

**Ten instances across four lanes, all one root: a summary standing in for the
distribution, or a space standing in for another space.** The cross-read caught
all ten.

## 7. Reproduce

```bash
export UV_CACHE_DIR=$PWD/.uv-cache
uv run --isolated --no-project --with numpy python scripts/w1_screen_m_degenerate.py
```
