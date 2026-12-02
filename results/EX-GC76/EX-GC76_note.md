# EX-GC76 — the knot pair test (results)

2026-11-30 | EXPLORATORY | PI CLOSED 2026-12-02 (Richard: "close 75-81.") | Claude | Plan `spec/EX-GC76_plan.md` (PI go-ahead 2026-11-29 19:12 UTC). Ran on the PI's PC (Windows 11, Python 3.13.2, NumPy 2.2.4, SciPy 1.16.1, MSVC kernel), 3 workers, 14.6 core-h against a 60 core-h cap. Our construction; not LaViolette's Model G and not Chain Theory. The Skyrme knot is a reference matter model, not Model Gc.

## Conclusion first

- **Every registered prediction fails.** The registered estimator (full-window quadratic, T = 8) gives:
  - R(4) = 0.957;
  - slope −0.030;
  - λ* = 2.55;
  - rest pull 1.13 of Newton.
- **The registered estimator measured a late bump, not the pull.** In all three gravity runs the coupled-minus-control momentum rises linearly to t ≈ 3. Then comes a common bump: faster rise at t = 4–6, a peak near t = 7, a fall by t = 8.
  - The bump follows the knots' in-well charge, which breathes by about 5% (rest pair: Q = 1.257, 1.298, 1.324, 1.312, 1.276 at t = 0, 2, 4, 6, 8).
  - Product-ansatz knots in a fresh well are not in equilibrium. Their breathing changes the force and swamps a quadratic fit over the whole window.
- **On the clean early window (post hoc, not scored) the pair lands near 75's frozen prediction:**
  - R(4) = 1.005–1.008;
  - slope −0.037 to −0.042;
  - λ* = 4.13–4.18 (75 froze 4.186);
  - rest pull 0.93–0.95 of Newton (P4's band was 0.93 ± 0.05).

  That window was chosen after seeing the data, so this is a reading only. It sits between H_GR (R(4) = 1.000) and the lattice-charge point model (1.010–1.014), on the lattice side.
- **What it means, provisionally.**
  - The knot pair does not show the large deficits of the free packets.
  - Its early-time response is close to the lattice source balance, which 75 showed tends to λ = 4 as h².
  - A clean test needs relaxed (non-breathing) knots in their wells. With these, the registered estimator has no stable window.

## Scores (registered, not re-scored)

| | Quantity | Prediction | Result | |
|---|---|---|---|---|
| P1 | λ* | 4.186 ± 0.06 | 2.55 | **FAIL** |
| P2 | R(4) | 1.006–1.018 (H_GR 1.000 ± 0.004) | 0.957 | **FAIL** (neither) |
| P3 | slope | −0.038 ± 0.006 | −0.0296 | **FAIL** |
| P4 | rest F₁ ÷ Newton | 0.93 ± 0.05 | 1.130 | **FAIL** |

- The reading rule's label in `summary.json` ("stress-free", because R(4) ≤ 1.004) is mechanical. It does not apply: R(4) is 4% below 1, which neither hypothesis predicts, and the cause is the estimator.
- The t ≥ 2 window, which the plan listed as a reading, is worse: R(4) = 0.913.

## Checks

- **C1 pass.** The rest-state SHA matches 75 and 26E1.
- **C2 pass.** The PC kernel matches the 26E1 NumPy reference to 7.5e-15.
- **C3 pass.** Initial residuals are 5.6e-11 to 8.4e-11.
- **C4 pass.** Control energies are conserved to 1.4e-10 and 1.5e-9.
- **C5 pass.** The upper knot's ΔP_y equals −(lower) to 1.3e-6.

## Post hoc window reading (`src/exgc76_window.py`, `window_reading.json`)

| window | R(4) | slope | λ* | rest ÷ Newton |
|---|---|---|---|---|
| t ≤ 1, line | 1.0051 | −0.0389 | 4.13 | 0.944 |
| t ≤ 2, line | 1.0065 | −0.0385 | 4.17 | 0.946 |
| t ≤ 3, line | 1.0058 | −0.0369 | 4.16 | 0.952 |
| t ≤ 3, quadratic | 1.0075 | −0.0419 | 4.18 | 0.931 |
| t ≤ 4, quadratic | 1.0017 | −0.0425 | 4.04 | 0.849 |
| t ≤ 8, quadratic (registered) | 0.9570 | −0.0296 | 2.55 | 1.130 |

The early windows agree with each other to about 0.002 in R. They start to drift once the window reaches the bump (t ≥ 3.5).

## Deviations

- **D1.** The budget was planned for 5 workers. The PI ran 3 to stay within RAM; I advised that. PC speed was about 1680 core-s per time unit for a coupled run, the same as the cloud and not the 2.4× slower I assumed from 72. So the total was 14.6 core-h, not 34.
- **D2.** The plan did not anticipate knot breathing. The early-window analysis was added after the registered scores were seen.

## Recompute

The cloud recompute from the copied PC records reproduces the PC's `recompute.json` exactly (design-matrix F₁, full and t ≥ 2, and the point models).

## Next (for the PI)

A clean pair test needs knots relaxed in their own pair well before the clock starts. Two ways:
- damped evolution with the fields on, then a restart;
- or a static solve in the frozen self-consistent well.

Separately, the fit window could be registered in advance on a criterion that does not see R, such as "until the charge changes by 1%". Either would be a new, separately registered study.
