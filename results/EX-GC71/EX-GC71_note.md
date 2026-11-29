# EX-GC71 — is the λ offset the packets' own stress? Result

2026-11-29 | EXPLORATORY | Claude | PI CLOSED 2026-11-29 (Richard: "you can close 69, 70, 71") | PI go-ahead 2026-11-29 03:54 UTC ("run it"). 0.42 core-h of a 2 core-h cap. Linux cloud container, Python 3.13.18, numpy 2.5.3. Plan `spec/EX-GC71_plan.md`; code `src/exgc71.py`; scoring `src/exgc71_summary.py`; recomputation `src/exgc71_recompute.py`. Our construction; not LaViolette's Model G and not Chain Theory.

## Conclusion

Mostly yes. The pair calibration λ* follows the packets' own stress, as GR's source balance predicts, and not the packet size.
- **Mass changes λ* a lot.** At fixed width, changing the mass moves λ* from 4.65 (m = 0.45) to 3.95 (m = 1.0). The size hypothesis predicted about 4.28 at all three masses, and it is ruled out by 0.23–0.37.
- **The heaviest packet sits below 4.** At m = 1.0 the lattice at λ = 4 gives R = 0.998, and λ* = 3.95. So "λ* > 4" was never a fixed property of the shift coupling: it is what free, stressed packets need.
- **Two of the three predictions pass.** Measured λ* is 4.646, 4.055 and 3.945 against predicted 4.573, 4.073 and 3.970. The lightest packet misses by 0.073, just outside the ±0.06 band. The λ-slope also changes with mass (P4 FAIL), so the leftover offset δ is not exactly constant: 0.16, 0.25, 0.26.

## Scores (gates as registered)

| | m | Π (lattice) | λ*_GR | predicted | measured λ* | |
|---|---|---|---|---|---|---|
| P1 | 0.45 | 0.214 | 4.804 | 4.573 ± 0.06 | 4.646 | FAIL (miss 0.073) |
| P2 | 0.8 | 0.082 | 4.304 | 4.073 ± 0.06 | 4.055 | PASS |
| P3 | 1.0 | 0.055 | 4.201 | 3.970 ± 0.06 | 3.945 | PASS |
| P4 | λ-slope within 15% of −0.0281 | | | | −0.0222, −0.0332, −0.0366 | FAIL |

Checks:
- **C1 PASS.** The midpoint depth matches m = 0.6 to 0.3% at every mass.
- **C3 PASS.** k-grid convergence to 1e-15.
- **C2 (reported).** The lattice v_E is 0.171, 0.185 and 0.187 at m = 0.45, 0.8 and 1.0 (0.179 at m = 0.6). The continuum packet velocity is about 5% higher, as in 68.

Readings:
- **δ = λ*_GR − λ*_lat** is 0.159, 0.249 and 0.255, a spread of 0.097. That fails the registered "constant" reading (< 0.08). It is near-constant for m ≥ 0.6 (0.23–0.26) and smaller for the lightest packet.
- **R_lat(4) − R_GR(4)** is −0.0035, −0.0083 and −0.0093.
- **With the σ = 5 slope** in place of each mass's own slope, λ* is 4.510, 4.065 and 3.929. P1 would still fail (4.510 against a lower bound of 4.513); this is reported, not re-scored.
- **H_size** is rejected at every mass.

## Recomputation

The design-matrix F₁ reproduces every R, slope and λ* to 1e-13. In the late window (t ≥ 2), λ* is 4.650, 4.076 and 3.967, so the conclusions hold in both windows. λ*_GR by radial quadrature agrees with the 3D sum to 1e-14. Shared dependencies: records, builders, evolve, `run_pair`, `k_for_v`.

## What it means (post hoc, not scored)

- **Most of λ*'s variation is GR physics.** Across 68, 69 and 71, λ* has ranged from 3.95 to 4.65. Most of that range is the GR stress effect for free wave packets. The lattice's lapse charge already carries GR's ρ + 3p, through the coincidence weight counting each hop a second time as stress. The shift source carries the momentum. "Calibrating λ" against R = 1 was calibrating against a dust target these packets do not obey.
- **The residual is smaller than the old offset.** It is the lattice relative to GR for the same packets: λ ≈ 4 − δ, with δ about 0.25 for heavier packets and 0.16 for the lightest. It depends on mass, as does the λ-slope (the shift response per unit λ weakens as Π grows). Its source is open.
- **Better targets for the next step.** A heavier, less stressed packet (m ≥ 1, wider σ), or a bound body with no net stress, gives a cleaner GR test of λ = 4. The other option is a GR prediction for the pair that goes beyond the source-balance relation used here, which is 69's empirical relation applied to the continuum, not a derived GR formula.

## Review corrections (after `review/EX-GC71_codex_review.md`, 2026-11-29)

- **Wording error fixed.** The σ = 5-slope line originally said "P1 would then pass". It does not: 4.510 is below the band's lower bound of 4.513. The line above now says so. The registered scores were already correct.
- **The GR target is not derived.** λ*_GR = 4(Q/E)/(1 + v²) applies 69's empirical source-balance relation to continuum source integrals. It is not a solved GR pair force: it supplies neither the metric across an extended probe nor the momentum the probe gains over the fit window. So "most of λ*'s variation is GR physics" and "a dust target these packets do not obey" are hypotheses that the mass scan supports, not results. The residual R_lat(4) − R_GR(4) uses the lattice's own slope, so it is not an independent check.
- **Withdrawn, as premature:** reading δ as a universal shift coupling near 3.77, calling it excess gravitational strength, and setting aside R = 1 as a target for consistently boosted preparations.
- **Mass also changes kinematics.** The lattice v_E is 0.171, 0.185 and 0.187, while R uses the nominal speed 0.2. The review's sensitivity check (R × √(1 − 0.2²)/√(1 − v_E²)) moves λ* to 4.392, 3.961 and 3.875. The ordering survives, and the span shrinks from 0.70 to 0.52.
- **Extrapolation.** The light-mass crossing lies 0.39 beyond the last simulated λ, more than the 0.26 interval used for its slope. Curvature in λ is untested.
