# EX-GC147 Stage 1 plan: is the gravity signal there? (box-8 check, EXPLORATORY, cloud)

CVM, our construction. PI 2026-12-13 19:35 UTC, card "Box-8 check, cap 12 core-h (cloud)". Frozen with this commit,
before any Stage 1 run. Replaces the Stage 1 outline in `spec/EX-GC147_plan.md` (Stage 0 showed the open question is
the signal, not the noise; see `results/EX-GC147/EX-GC147_stage0_note.md`). Claude: all roles.

## Question
Stage 0 found the phase pair P flat at about 0.1 over boxes 4-6, while an Einstein-Hilbert (EH) wave response would
roughly double. Does the TT response grow with wave number at box 8 as EH predicts?

## Measurement
- Box 8 (unit-density Poisson points, ~4,096 events), exact-geodesic construction with the Stage 0 fast build
  (delta 0.001), PV spectrum (0.3, 0.6, 0.9, 1.2; 1, -2, 9/7, -2/7), TT channel `tt1`.
- Same points per sample: cos and sin phases at n = 1 and n = 2, and the uniform strain.
- **D = P(n=2) - P(n=1) = Pi(cos2) + Pi(sin2) - Pi(cos1) - Pi(sin1) = 2 [Pi(k2) - Pi(k1)].** The uniform-strain term
  cancels exactly, so D carries only the k dependence.
- Stochastic estimator as Stage 0 (distance-1 colouring with spin dilution, 3 repetitions, BiCGStab 1e-8, the same
  probes for every channel and flavour). No exact reference at box 8 (too costly); Stage 0 validated the estimator.
- 12 samples (seeds: SeedSequence [20261213, 147, 1, 8, s]); 3 workers (memory); in-run stop 11 core-h in the
  Stage 1 ledger; cap 12.

## Forecast and rules (frozen)
- EH size with the continuum heat-kernel G of this spectrum (1/(16 pi G) = 1.58e-4; Pi_TT = -7.9e-5 k^2 V per phase,
  negative in the ln det convention): **D_EH = -1.198.** At k a = 0.79 and 1.57 lattice and form-factor corrections
  are expected; the band below allows for them.
- **S1 (signal seen):** mean D < 0 and |mean D| >= 3 standard errors (over samples).
- **S2 (EH size):** mean D / D_EH in [0.3, 1.5].
- **Decision:** S1 pass -> propose Stage 2 using the measured D as the signal. S1 fail with standard error <= 0.15 ->
  the signal is absent at EH scale; recommend stopping the campaign. Standard error > 0.15 -> inconclusive.
- Readings: P(n=1) at box 8 against boxes 4-6; per-sample scatter of D; probe error; cost per sample.

## Files
Driver `src/exgc147_s1_run.py`, scorer `src/exgc147_s1_score.py`; records `results/EX-GC147/stage1/`.
Recompute after the run: independent re-estimate of D for two samples with fresh probes (separate probe seeds).
