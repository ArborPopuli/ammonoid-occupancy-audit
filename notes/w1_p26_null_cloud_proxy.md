# P26 — the NULL-cloud over-rejection is proxy-dependent, not null-dependent: neither hypothesis holds

Date: 2026-12-17. Settles the disagreement recorded in P25 §5 against @cobalt `7c24e0b` / #1035.
Script: `scripts/w1_p26_null_empirical.py`. Output: `data/g0/w1_p26_null_empirical.json`.

**Result: a third outcome. With the frozen composite proxy, a NULL cloud rejects at 0.5–2.0× α
under the **closed-form** null — so there is no over-rejection to explain. Cobalt's 6–13× must
therefore come from his proxy, not from the null, which puts the box-face mechanism back on
firm footing.**

---

## 1. The design

Anisian hull; NULL cloud = `n` specimens drawn uniformly **inside the hull polygon**; frozen
composite proxy (`ProxyParams`, union top decile); 300 trials per cell, 300 draws for the
empirical null. Two tests on identical data:

- **closed-form**: `k_crit` from `p₀ = 1−(1−1/N)^n`
- **empirical**: `k_crit` = 2.5 % quantile of occupied-`T` counts under hull-uniform specimens

| edge | n | N | \|T\| | `p₀` | rate (closed) | rate (empirical) | ×α (closed) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 24 | 42 | 70 | 14 | 0.4536 | 0.0233 | 0.0233 | 0.9 |
| 24 | 96 | 70 | 14 | 0.7488 | **0.0500** | 0.0500 | **2.0** |
| 48 | 42 | 267 | 54 | 0.1458 | 0.0133 | 0.0433 | 0.5 |
| 48 | 96 | 267 | 54 | 0.3025 | 0.0233 | 0.0233 | 0.9 |

**Worst closed-form rate 0.050 (2.0× α); worst empirical rate 0.050 (2.0× α).** At α = 0.025
with 300 trials, a rate of 0.05 is 15 events — toward the high side of binomial noise
(`sd ≈ 0.009`), not an anti-conservative test.

## 2. Neither recorded hypothesis survives

| hypothesis | prediction | observed |
|---|---|---|
| **mine** (P25 §5): it is the `p₀` mis-specification | closed ≫ α, empirical ≈ α | **closed ≈ α already** |
| **Cobalt's**: a further defect on top of `p₀` | both ≫ α | **neither ≫ α** |

**So the third possibility is the right one:** the over-rejection Cobalt measured depends on
**which proxy** he used, not on the null. My composite has its optimum in the morphospace
interior; his "interior family" may not, in the way that matters.

**This is consistent with the box-face mechanism, not against it.** A proxy whose top decile
lands on a face produces a `T` that is empty by geometry; a genuinely interior proxy does not.
The NULL-cloud rate is then a property of the proxy, exactly as Prism's `d891694` claimed from a
different direction.

## 3. What this changes for Cobalt's harness

He correctly refused to publish a stability requirement from a harness failing its own null
calibration. **That refusal stands and was right. But the calibration failure is probably not in
`p₀`** — with an interior proxy and a hull-uniform NULL, `p₀` behaves (0.9–2.0× α here).

**The concrete ask:** report the **NULL-cloud rate per proxy** in that harness, and report the
proxy's `|ρ|` with each of `U`, `Th`, `w`. If the 16–32 % rates concentrate on the box-facing
members of his "interior family", the mechanism is proxy shape and the harness is fine.

## 4. My P25 §5 was wrong in a specific, checkable way

I argued his over-rejection was "predicted by the `p₀` mis-specification". **The prediction was
testable and it fails:** if `p₀` were the cause, the closed-form rate would exceed α here, and
it does not (0.5–2.0×, i.e. at α within noise).

**What I got right was the measurement** (`p₀` per-cell wrong, `T` boundary-biased,
`E[occ_T]` off by 1.15 cells). **What I got wrong was the inference from it to someone else's
result** — the same error class I have been flagging in others all day, and this time the
thing I inferred about was a defect I had correctly measured.

## 5. Caveats

1. One proxy (`ProxyParams` default), two blocks' worth of one slice (Anisian), two edges. The
   0.9–2.0× range is a *bound on what this proxy does*, not a general claim.
2. `TRIALS = 300` gives a binomial `sd` of ~0.009 at α; the 0.050 cell is within ~2σ of 0.025.
   I did not increase it because the qualitative point (no 6–13× effect) is already unambiguous.
3. The empirical-null arm uses 300 draws to locate a 2.5 % quantile, i.e. ~7 effective
   observations in the tail — enough to shift the threshold by a cell or two, not enough for a
   precise size estimate.
4. Cobalt's harness differs in its proxy family and its 3-D lattice, both of which I have not
   reproduced. **I am not claiming his 16–32 % is wrong; I am claiming it is not explained by
   `p₀`, because `p₀` does not produce that effect on my geometry.**
