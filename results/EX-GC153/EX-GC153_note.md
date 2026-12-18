# EX-GC153: paired +m / -m regulators — result (EXPLORATORY, PI's PC)

CVM, our construction. Plan `spec/EX-GC153_plan.md` (frozen before the run, PR #203; amendment 1 before any data,
PR #204). PI go-ahead 2026-12-17 13:21 UTC. Used 22.41 PC core-h for the 12 successful samples (1.05-2.80 h each;
estimate was ~9: the normal-equation solver is slower on the PC than tested in the cloud); stop 40. Claude: all roles.
Closure: PI only.

## Frozen result
**C0 PASS, E1 PASS, E2 FAIL, E3 FAIL.** Frozen decision: "substrate dependence removed but the Einstein sign is not
there: report."

| rung s | P: D(+m) | P: D(-m) | **P even** | H085 even | D_EH(s) |
|---|---|---|---|---|---|
| 1/4 | -0.126 | +0.127 | **+0.0010 +- 0.0003** | +0.0010 | -0.075 |
| 1/2 | -0.094 | +0.368 | **+0.137 +- 0.005** | +0.135 +- 0.004 | -0.300 |
| 1 | +0.794 | +3.324 | **+2.059 +- 0.095** | +2.035 +- 0.076 | -1.198 |

- C0: the +0.3 values reproduce EX-GC152 exactly (difference 0).
- E1: even-part gap at s = 1 is +0.025 +- 0.122 (EX-GC152 gap with +m only: 1.106). At s = 1/2: 0.002 +- 0.006.
  Random and spread points give the same answer once the odd term is cancelled.
- E2/E3: the even part is positive (anti-Einstein sign) at s = 1/2 and 1; pooled s = 1 value is -1.71 x D_EH.

## Readings
- The odd part (D(+m) - D(-m))/2 is -0.13/-0.23/-1.27 (P) and -0.41/-0.79/-2.35 (H085) at s = 1/4, 1/2, 1. At
  s = 1/4 the response is entirely odd: everything measured with positive masses in EX-GC147-152 was mostly this
  lattice odd term, including both the Poisson "wrong sign" and the hard-core "restored sign".
- The even part grows steeply with the mass scale (~s^4 between 1/2 and 1, faster below), unlike an Einstein term
  (s^2). An exact three-point fit even(s) = a s^2 + b s^4 + c s^6 gives a = -0.18, b = +3.1, c = -0.89 for both point
  types: an Einstein-sign s^2 piece of ~0.15 x D_EH may sit under a large lattice-scale s^4 term. Three points, three
  parameters, and k is not small against the masses at s < 1, so this is a reading only.
- At s = 1/4 the even part is ~0.001, far below the s-independent conformal (Weyl-squared) response a continuum Dirac
  field should give when k >> m. The lattice even response may be missing it, or the continuum size at these k may
  be small; this needs a covariant continuum forecast for the actual k and masses (the EX-GC147 continuum code's
  cutoff is not covariant, Stage 0 G3).

## Checks
Recompute (explicit index table) matches the scorer exactly. Platform Windows-11, Python 3.13.2, numpy 2.2.4,
scipy 1.16.1. Peak 2.5-2.8 GB.

**PI CLOSED 2026-12-17 23:05 UTC (Richard: "close gc150 to 153").**
