# EX-GC147 Stage 1: box-8 signal check — result (EXPLORATORY, cloud)

CVM, our construction. Plan `spec/EX-GC147_stage1_plan.md` (frozen before the run). PI go-ahead 2026-12-13 19:35 UTC,
cap 12 cloud core-h. Claude: all roles. Closure: PI only.

## Result
The response does grow with wave number, strongly and cleanly, but **with the opposite sign to Einstein-Hilbert (EH)
gravity**. D = P(n=2) - P(n=1) = **+0.767 +- 0.054** (8 samples), 14 standard errors from zero; the EH forecast is
D_EH = -1.198. Ratio D/D_EH = -0.64 +- 0.05.

Frozen scoring: **S1 FAIL** (needs mean D < 0), **S2 FAIL** (ratio outside [0.3, 1.5]). The frozen decision branch is
"S1 fail with standard error <= 0.15 -> recommend stopping the campaign". The scorer's wording for that branch,
"signal absent at EH scale (|D| < 3 SE)", does not describe this outcome: the signal is present, with the wrong sign.
The verdict is unchanged; only the label is inaccurate (recorded here, scorer not edited).

## Evidence
- Per sample D: 0.641, 1.030, 0.727, 0.635, 0.760, 0.609, 0.783, 0.953 (all positive). Sample sd 0.153; mean
  probe error per sample 0.025.
- P(n=1) = 0.137 +- 0.020 (sd 0.056) at box 8, against ~0.09-0.10 at boxes 4-6 (Stage 0): roughly flat again.
  P(n=2) = 0.904.
- The sign convention is the one in which the continuum determinant of the same spectrum is negative (Stage 0 G3:
  continuum TT, box 4, n=1 = -0.0375; EH estimate -0.050). So the lattice and continuum disagree in sign at these
  wavelengths (k a = 0.79 and 1.57); at box 4 the lattice was already 0.11 above the continuum (Stage 0 dev).
- Reading (not scored): at k a ~ 1 the substrate's own discreteness term dominates the TT response and is positive and
  steeper than k^2. Two wave numbers cannot separate a k^2 (EH) part from k^4 or form-factor parts. Reaching
  k a ~ 0.4 needs box ~16 (~20 core-h per sample at the measured cost ~N^1.05), out of reach here.

## Recompute
- Separate analysis path (`src/exgc147_s1_recompute.py analyse`): D rebuilt from the raw channel values; mean and SE
  agree with the scorer to 1e-17.
- Fresh-probe re-estimate, sample 0 (new probe seed, 1 repetition, D's four channels only): D = 0.708 vs 0.641 in the
  run; difference 1.7 x the expected probe scatter. Consistent. Trimmed from the planned two samples for cost
  (LOG 21:42 UTC).

## Budget and deviations
- Ledger 10.48 cloud core-h of the 12 cap (8 samples x ~1.22 h, + 0.72 recompute); not in ledger: ~3 min x 3 at the
  detached restart, ~1 min of a first recompute attempt, ~1 s for the dropped sample 8.
- Samples cost 4276-4594 s each (estimate was 3200 s), so the run was cut from 12 to 8 samples on cost alone, before
  any D was looked at (LOG 20:54 and 21:42 UTC). Runner restarted detached at 20:54 (background time limit).
- Platform: cloud Linux container, 3 workers + 1 for the recompute (see record `meta`).

## Files
`results/EX-GC147/stage1/records/D_L8_000-007.json`, `stage1_scores.json`, `recompute.json`,
`recompute_fresh_s000.json`, `ledger.jsonl`; log `results/EX-GC147/stage1_run_log.txt`.

**PI CLOSED 2026-12-13 23:23 UTC (Richard: "go ahead and close stage 0 and stage 1").**
