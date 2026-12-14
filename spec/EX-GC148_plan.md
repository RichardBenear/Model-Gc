# EX-GC148 plan: does the TT response turn over at long waves? (box 12, EXPLORATORY, PI's PC)

CVM, our construction. PI go-ahead 2026-12-14 17:02 UTC ("go ahead with that plan ... as high as 100 c-h"), cap
100 PC core-h. Frozen with this commit, before any box-12 run. Follows EX-GC147 (closed): at box 8 (k a = 0.79, 1.57)
the TT response grew with wave number, but with the opposite sign to Einstein-Hilbert (EH). Claude: all roles.

## Question
Does the response change direction at longer waves, as it would if an EH term of the expected strength sits under a
faster-growing discreteness term?

## Measurement
- Box 12 (unit-density Poisson points, ~20,736 events), same construction, fast build (delta 0.001), PV spectrum
  (0.3, 0.6, 0.9, 1.2; 1, -2, 9/7, -2/7), TT channel `tt1`, as EX-GC147 Stage 1.
- **D = Pi(cos2) + Pi(sin2) - Pi(cos1) - Pi(sin1)** on the same points and probes, k a = 0.52 and 1.05.
- Lean estimator: distance-1 colouring with spin dilution, **one** probe repetition (EX-GC147: probe scatter 0.034
  per repetition against sample scatter 0.153), BiCGStab 1e-8. Geometry built one channel at a time; checkpoint after
  each channel.
- 4 samples, seeds SeedSequence [20261214, 148, 12, s], probe seed offset 1. Driver `src/exgc148_run.py`.
- Code check before the run (cloud): the driver on box-8 sample 0 with the EX-GC147 recompute's probe seed must give
  that recompute's D = 0.70841 (same numbers, different code path) to 1e-6. **Done before the memory fixes:
  identical (difference 0.0 in all four channels); after the fixes the first channel again gave -0.83061.**

## Forecasts (frozen)
Per-volume TT response per phase pi(k) = A k^2 + B k^4, D = 2 V [pi(k2) - pi(k1)].
- **Turnover picture:** A = -7.9e-5 (EH, heat-kernel G of this spectrum), B = 4.20e-5 fitted to box-8 D = 0.767.
  Turnover at k a = 0.97. **Box 12: D = -0.73.** (Box 16 would give -2.83.)
- **No-EH picture:** A = 0, B fitted to box 8: **D = +0.77.** (Pure k^2 fitted to box 8: +1.73.)
- Expected sample scatter ~0.33 (box-8 0.153 x (12/8)^1.9).

## Rules (frozen)
Mean D and its standard error SE over samples.
- **T1 turnover:** D <= -3 SE -> the response turns over between k a 1.05 and 0.52: an EH-sign long-wave term is
  there. Next: box 16 to measure its size (propose, costed from these runs).
- **T2 no turnover:** D >= +3 SE. Then if D <= 0.77 - 3 SE (bending below the no-EH picture) -> box 16 is worth
  proposing; otherwise -> no EH-sign term down to k a 0.52; recommend stopping the line.
- **T3 flat:** |D| < 3 SE with SE <= 0.3 -> slope near zero at these waves; box 16 needed to decide.
- SE > 0.3 -> inconclusive; more samples only with a new PI go-ahead.
- Readings: scatter per sample, Pi per channel (cos vs sin phases), cost and peak memory per sample.

## Budget and memory
Cap 100 PC core-h; in-run limit 22.5 core-h CPU per sample (4 x 22.5 = 90). Estimated 13-19 PC core-h per sample
(lean box-8 sample 0.76 cloud core-h, box-6 0.19 -> cost ~N^1.22 -> box 12 ~5.3 cloud h, x 2.4-3.5 for the PC).
Peak memory after the memory fixes (chunked log maps, chunked facet volumes, freed temporaries, int32 indices; all
checked bit-identical to the old code at box 4): box 8 1.4 GB at setup, 1.9 GB after the first channel; box 12
expected ~9-10 GB. So **one worker** (4 samples one after another, ~2-3 days); if the PC reports a peak under 6 GB
after the first channel, a second worker may be started (resumable). Ledger `results/EX-GC148/ledger.jsonl`.

## Recompute
Separate analysis path: D, mean and SE rebuilt from the per-flavour values in each record (not from the stored Pi or
D), against the scorer. The box-8 code check above is the independent check of the estimator path.
