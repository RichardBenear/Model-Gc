# EX-GC147 Stage 0 note: tool built and checked; noise measured; the expected signal is not yet visible (EXPLORATORY)

CVM (Counted-Vacuum Model), our construction. Plan `spec/EX-GC147_plan.md`. Go-ahead 2026-12-13 18:09 UTC (card "Run
Stage 0, cap 4 core-h (cloud)"). Cloud (Linux, 4 cores), Python 3.13, numpy 2.5.3, scipy 1.18.1. Compute: 3.08 cloud
core-h in the ledger (`results/EX-GC147/stage0/ledger.jsonl`), plus up to ~0.2 lost when the in-run stop terminated
three in-flight jobs; within the 4 core-h cap. Scores: `results/EX-GC147/stage0/stage0_scores.json`
(`python src/exgc147_score.py`). Claude: all roles.

## In short
- **The tool works.** The fast linear-response build reproduces the full exact-geodesic build to round-off (1e-15),
  including Delaunay flips, at 2-7x the speed. The probe-vector estimator agrees with exact determinants within its
  error bars in 15 of 16 samples. A separate recompute (full builds, dense determinants) agrees to 1.5e-5.
- **The phase pair keeps the noise in check.** Per sample, single channels scatter by up to 0.15 / 0.64 / 0.82 at boxes 4 / 5 / 6;
  the pair P scatters by 0.038 / 0.062 / 0.080 (about 10x less at box 6). P's scatter grows about as L^1.9, the same rate as
  an Einstein-Hilbert (EH) signal would.
- **But P does not grow with box size.** Mean P is 0.091 +- 0.013, 0.103 +- 0.023, 0.100 +- 0.033 at boxes 4, 5, 6.
  An EH-size wave response would roughly double from box 4 to box 6. So the long-wave signal that would give G is not
  visible yet at these boxes; P may be dominated by a box-independent piece (the uniform-strain term U), or the
  k^2 signal may be smaller than the EH estimate used in the projection.
- **The frozen projection rule says "propose Stage 1" (1.1 cloud core-h at box 10), but it assumed an EH-size signal.**
  With the signal unseen, that number is not reliable. A box-8 check of P(n = 2) - P(n = 1), which cancels U, would
  settle it.

## Gates
| gate | criterion | result | verdict |
|---|---|---|---|
| G0 frame choice (item 4) | ln|det| unchanged to 1e-9 under local frame rotations | smooth rotations (angles <= 0.6): 1.5e-16; rough (independent large rotation at each vertex): off by 2.4-6.8 in ln|det| (relative 4e-3) | smooth **PASS**, rough **FAIL**; seed 1 not run (the job hit its 1500 s timeout) |
| G1 fast build | entries equal the full build to 1e-8 on shared edges; no unmatched edges | max entry difference 1.3e-15, ln|det| difference <= 4.5e-13, 0 unmatched edges (boxes 4, 5; TT and conformal; +-0.001) | **PASS**; speed-up 2.0-6.6x (5x target not met everywhere; reading) |
| G2 estimator | each sample within 3 standard errors of exact; mean z^2 in [0.4, 2.0]; 10 samples per box | box 4: 9 samples, one at z = -3.73, mean z^2 2.19; box 5: 7 samples, max 1.71, mean z^2 1.12 | **FAIL** (one outlier and incomplete counts); see reading |
| G3 continuum | cutoff convergence 1% (TT, conformal, Newtonian), 1e-3 of TT (lapse) | TT cos 1.4% (box 4), 3.4% (box 5); conformal 3.5%; Newtonian 0.01%; lapse 0.6%; boxes 10-12 not run | **FAIL** |

Readings on the gates:
- **G0.** Rotating the frame changes nothing when the rotation from one event to the next stays small. When
  neighbouring frames differ by large angles, each link's spin rotation is lifted on its own, and its sign can come
  out on the other branch, which changes the spin structure. Making the rough case exact needs the frame rotation lifted
  at each event (a Spin(4) element per vertex), which our construction does not yet do. For item 4 this means: local
  frame rotations are free when frames vary smoothly; arbitrary per-event rotations need per-vertex spin lifts.
- **G2.** z-scores use the scatter of only 3 probe repetitions, so their own uncertainty is large; one |z| of 3.7 in 16 is
  not unusual under that error. The mean bias over all 16 samples is small (mean z -0.34). The criterion was set
  before the run and is scored as written.
- **G3.** The continuum code's cutoff is on coordinate momenta, which is not covariant: its uniform-strain response
  grows with box volume (-0.080 at box 4, -0.170 at box 5) and with the cutoff. A covariant continuum target (exact
  one-loop response in momentum space on the torus) is needed before any lattice/continuum ratio for G.

## N1 readings (TT, n = 1, phase pair P = Pi(cos) + Pi(sin) - Pi(uniform))
| box | samples | mean P | sd per sample | probe sd per repetition | CPU s per sample | of which build / solves | fraction of vertices rebuilt (flips) |
|---|---|---|---|---|---|---|---|
| 4 | 9 | 0.091 | 0.038 | 0.017 | 109 | 63 / 40 | 14% |
| 5 | 7 | 0.103 | 0.062 | 0.024 | 321 | 158 / 108 | 15% |
| 6 | 6 | 0.100 | 0.080 | 0.024 | 599 | 355 / 237 | 16% |
- Exponents in L: sd of P 1.86; probe sd 0.96. All cost components grow about as N^1.03-1.09.
- BiCGStab: 16-21 iterations per solve; ~3,400-3,600 solves per sample (distance-1 colouring, 18-19 colours,
  spin dilution, 3 repetitions).
- Single channels (cos, sin, uniform) scatter per sample by 0.15/0.09/0.14 (box 4), 0.38/0.40/0.64 (box 5), 0.47/0.40/0.82 (box 6); the pair removes most of it.

## Projection rule (frozen in the plan; formula committed during the run, before the data were complete)
Box 10, minimal set (TT n = 1-3 plus conformal n = 1): sd of P 0.21, ~3.0 h per sample, signal difference
P(3) - P(1) = 5.0 if EH-size, so 0.4 samples and **1.1 cloud core-h → verdict "propose Stage 1"**. This verdict rests on
the EH-size signal assumption, which the flat mean P does not support. If the true k^2 signal were 25x smaller, the same
rule would give ~600 core-h.

## What it means
The new tool is ready: exact, faster, and with probe and placement noise both kept well below the per-sample scatter of
the single channels. The open question is the signal. Stage 1 should be the cheapest decisive test of it: box 8, TT
phase pairs at n = 1 and n = 2 on the same samples. Their difference removes the uniform-strain term, and an EH-size
signal would be about 1.2 against a per-sample scatter of about 0.14 (so ~12 samples suffice; ~0.9 cloud core-h per
sample, ~10-11 core-h in all). If the difference is consistent with zero at that precision, G from this vacuum is much
smaller than the heat-kernel estimate, or the lattice suppresses it at these wavelengths, and the campaign should stop.

## Files
`src/exgc147.py` (fast build), `src/exgc147_g0.py`, `src/exgc147_g1.py`, `src/exgc147_g3.py`, `src/exgc147_run.py`
(G2/N1 driver), `src/exgc147_score.py`, `src/exgc147_recompute.py`, `src/exgc147_ledger.py`; records in
`results/EX-GC147/stage0/`.

**PI CLOSED 2026-12-13 23:23 UTC (Richard: "go ahead and close stage 0 and stage 1").**
