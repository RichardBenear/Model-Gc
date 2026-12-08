# EX-GC122 Stage 2: counted fermion vacuum on 2+1 CDT with no gravity action (EXPLORATORY)

Our construction (Counted-Vacuum Model, CVM). Plan: `spec/EX-GC122_stage2_plan.md`; pre-run note: `spec/EX-GC122_stage2_prerun.md`.
Run on the PI's PC (Windows, Python 3.13.2, numpy 2.2.4, scipy 1.16.1), 2026-12-07/08. Implementation, run and analysis: Claude.
Closure: PI CLOSED 2026-12-08 00:20 UTC (Richard, all of EX-GC122: Stages 1a-1a4, 1b, 2).

## Result first

1. **The counted vacuum does stiffen the geometry, as calibrated (A2, A3 pass)**: the configuration-level fermion
   free energy tracks the volume-profile kinetic term with c_K = -0.025 +- 0.006 per flavour (z -3.8), about 14x the
   continuum heat-kernel estimate. The move-level k0 shift (A1) came out +0.0066 +- 0.0018 per flavour, the wrong
   sign for the frozen forecast (FAIL).
2. **Switching the vacuum on did not raise the induced G as forecast (B1 FAIL)**: 1/Gamma went from 0.228 (vacuum
   off, k0 0) to 0.208 (vacuum on), against a forecast 0.259. The sampler cross-check (B5, reweighting the
   vacuum-off chains) predicts 0.233, z 2.7 away from the delayed-acceptance runs, so **by the frozen rule the
   vacuum-on readings B1, B2, B4 are not reliable**. B2 (deficit ratio 0.60 +- 0.23 vs 1.09) is unresolved; B4 FAIL.
3. **Main mechanism finding (B3, "entropic")**: the deficit slope from the counted point mass is the same at k0 = 0
   (1.98 +- 0.38) and k0 = 4 (2.00 +- 0.37), ratio 1.01 +- 0.27, although the minisuperspace G_eff differs 5.7x
   (forecast ratio 5.74 if the deficit followed G). In fixed-T CDT the deficit sourced by the counted coupling does
   not track the induced Newton constant. This agrees with the Stage 1b argument: with lapse 1 and fixed T the
   deficit 8 pi G M is a Hamiltonian-constraint effect that this ensemble does not impose; what we measure is a
   local entropic/linear-response bias, not gravity sourced through G.

## Scores (frozen criteria; `score.json`)

| Item | Forecast | Measured | Verdict |
|---|---|---|---|
| A1 move-level k0 shift / flavour | < 0 | +0.0066 +- 0.0018 | FAIL |
| A2 c_K resolved, \|z\| >= 3 | < 0 | -0.0249 +- 0.0065 (z -3.85) | PASS |
| A3 lattice / continuum within 30x | | 13.7x | PASS |
| B1 1/Gamma vacuum on | 0.259 | 0.208 +- 0.006 (tol 0.039) | FAIL |
| B2 deficit ratio on/off | 1.09 | 0.60 +- 0.23 | unresolved |
| B3 deficit slope ratio R/E (k0 4 vs 0) | 5.74 if G-sourced | 1.01 +- 0.27 | "entropic" |
| B4 deficit / GR(G_eff) | 1 +- 0.1 | 1.16 | FAIL |
| B5 reweighting vs DA, 1/Gamma | agree | 0.233 vs 0.208, z 2.69 | FAIL |
| C1 records, D1, D2 | pass | pass | PASS |

Minisuperspace 1/Gamma: E (k0 0, off) 0.2276 +- 0.0083; R (k0 4) 0.0397 +- 0.0059; F (k0 0, on) 0.2081 +- 0.0064.
Deficit delta2 slopes (rad per unit M_plan): E 1.98 +- 0.38, R 2.00 +- 0.37, F 1.19 +- 0.39.

## Separate recomputation (`recompute.json`, `src/exgc122s2_recompute.py`)

Independent path from the raw records (own regression and replica errors; shares the record files and the geff
helper). Agrees: 1/Gamma E 0.2268, R 0.0389, F 0.1990; c_K per-replica -0.0194 +- 0.0029; k0 shift 0.0066 +- 0.0018.

## Deviations (all disclosed)

- Dirac-Kahler (Hodge) fermions, not spinors (same 3D a1 curvature coefficient); flagged in the plan.
- D2 gate: v1 failed (separately tuned k3; fixed by continuing the DA chain from the base state). Run 1 narrow miss
  (z -2.01); the pooled three-run D2 of record was chosen after seeing run 1.
- Phase 2 launch interrupted when the terminal window was closed: ~5.1 core-h lost, no records; relaunched hidden.
- Cost: F (vacuum-on) jobs ran ~2.5x the estimate under parallel load. Cap raised 40 -> 48 -> ~75 by the PI.
  Counted 47.4 core-h + ~5.1 lost = ~52.5 core-h.
- 7 of 12 F jobs are partial (600-800 of 1000 blocks); the >= 400-block rule was set before the F data were analysed.

## Post hoc (not scored)

- F replica scatter is large (1/Gamma 0.18-0.29); F_M1 alone gives 0.231 vs E_M1 0.241.
- Reweighting predicts only a +0.005 change of 1/Gamma, so the linear c_K additivity forecast (B1) overstated the
  effect; the vacuum's effect on the volume profile is small at N_f used and within the sampler disagreement.

## Reading for the core goal

Stage 2 does not show a point mass inducing a deficit through a vacuum-induced G. The clearer lesson is B3: in this
ensemble the deficit is insensitive to G altogether, so no fixed-T, lapse-1 CDT measurement of this kind can test
induced gravity. Suggested next (not requested): impose the constraint route (sum over T / locally causal DT, or
measure the deficit through the Hamiltonian constraint), before spending more compute on vacuum sampling.
