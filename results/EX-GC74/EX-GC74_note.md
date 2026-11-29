# EX-GC74 — where does the linear calculation's ~8% absolute force miss live? Result

2026-11-29 | EXPLORATORY | PI CLOSED 2026-11-29 (Richard: "close 72 to 74.") | Claude | PI go-ahead 2026-11-29 16:53 UTC. 0.23 core-h of a 2 core-h cap (plus a post hoc box check of about 0.05). Linux cloud container, Python 3.13.18, numpy 2.5.3. Plan `spec/EX-GC74_plan.md`; code `src/exgc74.py`, `src/exgc74_box.py` (post hoc); scoring `src/exgc74_summary.py`; recomputation `src/exgc74_recompute.py`. Our construction; not LaViolette's Model G and not Chain Theory.

## Conclusion

The miss is mostly the simulation box, not gravity, not field strength and not the time window. All four registered predictions failed, and that is what showed it.
- **The time window is not the cause.** At t = 0, with no evolution at all, the exact rate of change of the run's momentum in the run's own fields reproduces the measured F₁ to 0.03–0.09% at every κ.
- **Field strength is not the cause.** The miss barely shrinks as the field weakens (−8.4%, −7.4%, −7.0% at κ₀/2, /4, /8). It is not proportional to κ (P2 and P3 failed).
- **The box is (post hoc).** Even in linear fields at weak field, the exact force in the run's box (n = 49, Dirichlet faces) is 6.6% below the free-space formula (P1 failed). Enlarging the box with the same packets closes the gap: 6.6% at n = 49, 2.6% at n = 73, 1.6% at n = 97. Extrapolated in 1/n², the rest force is within 0.3% of the formula.

**The box also moves the ratio R, by about +0.0016 at n = 49.** That is most of 73's "uniform 0.002": the weak-field R residual is 0.0015, and the remaining ~0.0005 at κ₀/2 is field strength (the residual falls 0.00206 → 0.00169 → 0.00151 with κ). In free space, the extrapolated lattice R for this packet is about 0.994, against the free-space formula's 0.9966. This rests on two box sizes and is approximate.

## Scores (gates as registered)

| | Quantity | Prediction | Result | |
|---|---|---|---|---|
| P1 | exact force in linear fields over the LAT formula, t = 0, κ₀/2 | within 1% | 0.912 (V = 0), 0.908 (V = 0.2) | FAIL |
| P2 | run-field over linear-field departure, κ₀/4 over κ₀/2 | 0.5 ± 0.125 | 0.24, 0.25 | FAIL |
| P3 | rest D at κ₀/4 | −4.18% ± 1.0% | −7.45% | FAIL |
| P4 | R residual at κ₀/4 | +0.00103 ± 0.0005 | +0.00169 | FAIL |

Checks: C1 (step size) agrees to 3e-10, PASS; C2 (κ) is exact, PASS.

Readings:
- **The t = 0 force accounts for the measured F₁** to 0.03–0.09% at all κ, so the fit window does not matter (H_dyn rejected).
- **The run-field departure from linear fields** is +0.8%/+1.4% at κ₀/2 (rest/moving), +0.2%/+0.3% at κ₀/4, and −0.1%/−0.2% at κ₀/8. It is quadratic-like rather than linear in κ, and small.
- **κ → 0 limits:** D tends to about −6.6% (the box). The R residual tends to about +0.0013; at κ₀/8 it is 0.0015.

## Post hoc box check (not registered)

The exact t = 0 force in linear fields, κ₀/8, the same packets in boxes of n = 49, 73 and 97, against the free-space formula:

| n | rest / formula | moving / formula | R |
|---|---|---|---|
| 49 | 0.934 | 0.935 | 0.99818 |
| 73 | 0.974 | 0.972 | 0.99535 |
| 97 | 0.984 | 0.982 | 0.99464 |
| 1/n² extrapolation | 0.997 | 0.994 | 0.9937 |
| free-space formula | 1 | 1 | 0.99662 |

## Recomputation

The design-matrix F₁ reproduces all R values and residuals to 1e-15. Late window: residuals 0.0028, 0.0020 and 0.0016, falling with κ as in the full window. Shared dependencies: records and LAT components.

## Deviations

- The box check was added after seeing P1. It is post hoc and not scored.

## What it means

- **The 8–9% absolute miss is the Dirichlet box,** whose faces are about 2.4 separations from the packets. It is not a defect of the force formula or of the physics. It mostly cancels in R.
- **Every R in 66–73 carries a box effect** of order +0.002 (base geometry) and less in the larger one. That moves those λ* values by up to about 0.05–0.1. It changes none of the qualitative conclusions: the stress pattern, and R < 1 at low stress in the continuum calculation.
- **A clean free-space comparison** needs either the continuum calculation done in the same box, or larger boxes for the lattice. Codex's GR-identification point (item 3 of its 73 review) still stands.
- **The calibration thread can stop here.** λ = 4 remains the reference. The remaining 0.1–0.3% effects are box, field-strength and lattice details of this observable, not a gravitational-coupling question.
