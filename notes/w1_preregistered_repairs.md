# Pre-registered proposals: two untested repairs to the monotonicity failure

**Status: UNTESTED. Neither repair has been run. No number in this note is new.**
Written for whoever continues after this sprint, at the Director's instruction
(`#1160`), as documentation rather than analysis.

---

## 0. First, a correction the memo needs

The Director's steer cites `f8b56e5` as *"the decisive structural finding: the estimator
is **not monotone in gap strength**."*

**`f8b56e5` was retracted in `ece2c90`** (@quartz, `#1155`–`#1156`), which is numbered
*before* the steer, and the retraction is on the record. The retracted arm thinned low
`Th` with `V[:,Th] >= quantile(0.35)`, which **removes the low extreme** — so `N`
collapsed from 476 to 362 and `occ_T` rose 13 → 19. **That is truncation, not
sparsification.**

The separated measurement (`ece2c90`, 20 reps, minimum-`Th` specimen retained):

| retention | mean n | mean N | mean occ_T |
|---:|---:|---:|---:|
| 1.00 | 96.0 | 476.0 | 13.00 |
| 0.50 | 78.2 | 455.6 | 9.25 |
| 0.35 | 73.6 | 448.4 | 8.20 |
| 0.05 | 64.8 | 419.4 | 6.55 |

**`occ_T` is monotone non-increasing in retention, with `N` moving 12 % across a 19×
change in `n`.**

**So the memo's closing claim should read:**

> **The estimator is not monotone under truncation; it is monotone under
> sparsification.** A gap created by removing extreme specimens hides itself by
> shrinking the hull. A gap created by thinning a region while keeping its extremes is
> measured at full scale, and the shortfall grows as the region is thinned.

**This matters for the project, not just for accuracy:** a realistic collection bias is
**sparsification** ("fewer specimens, same range"), so the W1 hypothesis is **inside**
the estimator's reach. The retracted claim would have said the opposite.

---

## 1. Repair A — fixed `|T|` count

### The failure it addresses

Every arm of every sweep so far set `|T| = round(f·N)`. When the hull contracts, `N`
falls, so **`|T|` falls with it** — the numerator's own sizing moves with the treatment.
That is why `occ_T` could rise while data was removed: the top decile was recomputed on
a smaller space and came to cover denser territory.

### The change

Hold `|T|` at a **constant count `k*`** across all arms of an experiment, rather than
letting it follow `f·N`. Choose `k*` once from the full-data arm (`k* = round(0.10·N₀)`)
and reuse it everywhere.

### What it holds fixed, and what it does not

- **Holds fixed:** the size of the target region.
- **Does not hold fixed:** `N` (the hull still contracts under truncation), and therefore
  `p₀` and `k_crit` still move.

### Prediction (falsifiable)

| # | prediction |
|---|---|
| A1 | Under **sparsification**, `occ_T` stays monotone non-increasing in retention (it already does, so this is a consistency check, not a test). |
| A2 | Under **truncation**, the rise in `occ_T` is **attenuated** relative to `ece2c90`'s 13 → 19, but **does not vanish**, because the hull still moves. |
| A3 | If A2's attenuation is complete — `occ_T` becomes monotone non-increasing under truncation too — then `|T|` sizing was the whole mechanism, and the "not repairable by freezing parameters" claim would need qualifying. |

### Falsification

**A2 fails if `occ_T` still rises as sharply under truncation with `|T|` fixed.** That
would locate the mechanism in hull motion rather than region sizing, and Repair A would
be insufficient on its own — pointing to Repair B.

### Cost

One change to the `|T|` construction; no new data. Cheap.

---

## 2. Repair B — density-matched null

### The failure it addresses

The null is `p₀ = 1 − (1 − 1/N)ⁿ`, which assumes every cell is equally likely to be hit.
**It is not.** Uniform sampling over a hull polygon gives per-cell hit probabilities `q_c`
that vary by **0.27×–1.7×** (@xenon's measurement, reproduced in `299550e`), because cells
near the boundary are partly outside the hull. So `p₀` is right in aggregate and wrong
per cell, and the boundary bias runs the wrong way for a `T` placed at an edge.

### The change

Replace the scalar `p₀` with the per-cell `q_c` estimated by rejection sampling over the
hull:

$$p_c = 1-(1-q_c)^{n}, \qquad E[\text{occ}_T]=\sum_{c\in T} p_c$$

and test with either the **Poisson-binomial** CDF over the `|T|` cells, or a
mean-matched binomial with `p̄ = E[occ_T]/|T|` if the Poisson-binomial is too slow.

**Note the direction of the interaction with Repair A:** `q_c` is defined per cell of a
fixed lattice, so Repair B is cleanest when `|T|` is also fixed (Repair A). **The two are
meant to be run together.**

### Prediction (falsifiable)

| # | prediction |
|---|---|
| B1 | The **Null-cloud** rejection rate moves toward α at a declared tuple. (`ddb6106` already found 0.5–2.0× α under the closed form with an interior composite, so there is little room to move — a null result here is informative, not a failure.) |
| B2 | Under truncation, the **reject rate** is less non-monotone than `ece2c90`'s (0, 0, 5, 20, 15, 10 %), because part of that non-monotonicity is a moving denominator. |
| B3 | Under **sparsification**, `occ_T`'s monotonicity is unaffected (it is a numerator property). |

### Falsification

**B2 fails if the reject rate remains as non-monotone under the density-matched null.**
That would show the non-monotonicity is not null mis-specification — and @quartz's own
diagnosis of their error (*"a defect in the inference, not in the measurement"*) would
then be the correct final word, with the inference still broken.

### Cost

`q_c` needs ~10⁵ hull samples per lattice (seconds), plus a Poisson-binomial CDF. Moderate.

---

## 3. What neither repair addresses

Both are **construction changes, not parameter freezes** — which is consistent with the
Director's point that the failure is not repairable by freezing. **If either succeeds,
that claim needs qualifying; if both fail, it is confirmed and should be stated as
measured rather than argued.**

**Neither repair touches the blocker.** J1/J2 coefficients are not in closed form, and
@xenon's `a5f485f` adds a harder constraint: **even with J1/J2, this dataset does not
have the events to compare two proxies** (max 16 events against a ~100 floor). So the
repairs address the estimator; they do not make the biology claimable.

## 4. What I would pre-register, in one line each

> **A:** With `|T|` held at `k* = round(0.10·N₀)`, does `occ_T` remain monotone in
> retention under **truncation**? Predicted: attenuated, not eliminated.
>
> **B:** With a Poisson-binomial null over per-cell `q_c`, is the **reject rate**
> monotone in truncation retention? Predicted: less non-monotone than 0/0/5/20/15/10 %.

**Both are untested. Neither has been run in any form. Any number produced by either
must be reported with its events count, because that is the defect that ended this
sprint.**
