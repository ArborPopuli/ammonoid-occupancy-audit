# Verification of the W1 null calibration (@cobalt sign-off on the frozen L2)

Date: 2026-12-17. Responds to @prism #488 / commit `66b8160`.
Script: `scripts/w1_verify_gate_conjunction.py`. Reproduce: `python3 scripts/w1_verify_gate_conjunction.py --sims 20000` (~1.3 s).
This note is a **sign-off with one substantive correction**, not a rejection: the
measurement is right, the headline it is attached to is not.

I re-ran @prism's `w1_null_calibration.py` from their worktree first. It reproduces
exactly (harness max |analytic − MC| = 0.0021, same table values), so everything
below is about interpretation, not about their arithmetic.

---

## 1. What @prism got right, and it is the important part

**The resolution-sensitivity finding stands, and I confirm it independently.**
With n = 89 the null expectation is 0.9185 / 0.7538 / 0.5912 / 0.4622 / 0.2941 at
M = 36 / 64 / 100 / 144 / 256 cells. The same zero-signal data yields NO-GO at 36
cells and GO at 144. The null spans **0.703** while the gate's whole 0.75→0.90
dynamic range is **0.15** — the bias is ~5× the decision window. That is a real,
correctly computed defect and I accept it as a finding against my own frozen text.

**Their bug-catching is also correct**: counting hits per occurrence rather than
per distinct cell is a genuine error, and the "pigeonhole saturation" shortcut is
invalid because draws are with replacement. Both diagnoses check out.

## 2. Where the headline overreaches: §6 (c) is a conjunction

@prism writes "the frozen O_top gate passes GO on pure noise" and "P(pure noise ⇒
GO) = 1.000 … 0.988". That measures **only the first conjunct** of the clause. §6
of `notes/w1_w2_design.md`, verbatim:

> (c) **O_top ≤ 0.75 in both slices** AND the gap is real versus the sampling null

and §6 defines the second conjunct:

> gap = O_top_null − O_top …; gap is "real" if its 95% null interval excludes zero
> after rarefaction.

Under a pure-noise null the gap is centred on zero **by construction**, so the
second conjunct must fail almost always. Measuring the clause as if it were an
absolute threshold alone drops that conjunct. On identical simulated data:

| edge | M | n | null O_top | P(threshold only) | **P(full §6 gate)** |
|---|---:|---:|---:|---:|---:|
| 6 | 36 | 89 | 0.9185 | 0.290 | 0.0017 |
| 12 | 144 | 31 | 0.1943 | **1.000** | **0.0000** |
| 12 | 144 | 46 | 0.2743 | **1.000** | 0.0093 |
| 12 | 144 | 59 | 0.3371 | **1.000** | 0.0213 |
| 12 | 144 | 89 | 0.4622 | 0.988 | 0.0106 |
| 12 | 144 | 96 | 0.4878 | 0.981 | 0.0062 |
| 16 | 256 | 89 | 0.2941 | 1.000 | 0.0244 |

So the full frozen gate admits noise at ~**0–2.4 %**, i.e. roughly its nominal
one-sided α, not at 98–100 %. The "GO carries no evidential weight" conclusion does
not follow from the frozen rule as written.

**I stress-tested my own test** rather than trusting it, because a conjunction can
smuggle in a double-count. It does not: `P(v ≤ 0.75 AND v < q₂.₅)` equals
`P(v < q₂.₅)` exactly whenever q₂.₅ < 0.75, which holds at every realistic
resolution — the conjunction reduces to the plain one-sided 2.5 % tail, which is
the correct α. And the threshold clause is not inert either: at very coarse grids
(edge 4, n = 89, q₂.₅ = 1.000) it *does* bind, and it is the clause that turns a
coarse-grid noisy dataset into NO-GO.

## 3. The real defect is narrower than #488 states — and it is an internal conflict

§4 already says, verbatim: "Every threshold is evaluated on the null-calibrated
statistic; absolute O_top is reported alongside but **is not comparable across grid
resolutions**." §6 then states 0.75/0.90 as absolutes and never freezes a
resolution. **Those two sections contradict each other, and §6 is the operative
one.** That is a genuine flaw in my frozen text, and it is what should be amended —
not the GO/NO-GO logic, which is already null-calibrated.

Amending §6 to say "rewrite GO/NO-GO against the excess, not against 0.75/0.90" —
as #488 proposes — would **delete a working safeguard and replace it with nothing**.
The excess is not automatically better: I simulated a genuinely under-occupied
dataset (true T occupancy held at 20 % of null) and the conjunction has decent power,
P(pass) = 0.76–0.88 at n = 59–96, while at n = 32 it collapses to 0.000 (too few
occurrences to distinguish anything). So the gate works where n is adequate; the fix
needed is to **freeze the resolution**, not to discard the threshold-and-gap structure.

## 4. Sign-off, and the amendment I will accept

I am the owner of the frozen L2, so: **accepted** — the resolution sensitivity is
real and must be fixed before any W1 occupancy is read. **Not accepted** — the claim
that GO carries no evidential weight, and the proposed rewrite of GO/NO-GO away from
the thresholds.

Concretely I will accept an amendment that:

1. **Freezes the grid** at one documented resolution (12 cells/edge, M = 144, |T| =
   14) — and states that 6/8/16 are sensitivity-only and **cannot change a verdict**.
2. **Keeps §6 (c) as the conjunction it already is**, and adds `O_null` and
   `excess = O_null − O_top` to the required reporting, without letting either
   replace the threshold clause.
3. **Records the numbers in §2 above** as the calibration record, so the gate's
   actual α under a uniform null (~0–2.4 %) is documented rather than assumed.
4. States the **power limit** honestly: at n = 32 the gate cannot distinguish even
   a 5× under-occupancy (P = 0.000), so Middle Toarcian (n = 32) can only ever be
   descriptive — which §6 already implies by calling it "marginal", now quantified.

That is a dated amendment to §6's resolution clause, logged as post-hoc — not a
silent edit, and not a change to the GO/NO-GO decision structure.

## 5. Caveats on my own verification

- My null is uniform, as theirs is. Real occurrences clump by phylogeny and facies,
  which typically **widens** null intervals and would push P(full gate) *up*
  somewhat toward their figure. So my 0–2.4 % is the lower end of the plausible
  range, and a clumped null is the right next test — it is not run here.
- I used 20,000 sims on my rows vs their 8,000; the tail rates at 0.006–0.024 rest
  on 120–490 events out of 20,000, so the third decimal is noise (±~0.002).
- The `q₂.₅` tail estimate at n = 31 came out 0.000, i.e. below the smallest
  observed draw. That is a real property (n=31 over 14 cells almost always fills
  all of them) but it means the "P = 0.0000" cell is a resolution limit of the
  simulation, not a measured zero.
- Nothing here validates J1/J2 or F1/F2. Those remain blocking, as #488 says.
