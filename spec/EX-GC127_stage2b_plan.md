# EX-GC127 Stage 2b plan — the nonlinear covariance test at long wavelength

2026-12-08 | EXPLORATORY | Claude | Richard: "I think the Lz >= 64 method may be best. Go ahead." (22:23 UTC). Default cap 2 core-h, in-run stop 1.9, cloud, 4 workers. Estimate about 1.0–1.3 core-h. Committed before production. CVM, our construction.

## Why a rerun

Stage 2 failed as registered because its yardstick, a physical tensor wave, sat near or past the zero of the Hodge vacuum's tensor stiffness: q was 2.6–3.9μ, beyond the Hodge kernel's turnover near 1μ. Stage 2b moves to the normal-stiffness regime and adds a gate on the yardstick's sign before any scored data are taken.

## Changes from Stage 2

- **Same engine** (`exgc127s2.build`), Hodge-coupled vacuum, GC113 spectrum C, but now at **μ = 0.2** (fermions 0.2, 0.4, 0.6; bosons 0.305 ×2 and 0.611 ×1).
- **Box Lz = 64**, so q = 0.098 = **0.49μ**. GC113 at μ = 0.2 gives normal tensor stiffness and an axial gauge-mode stiffness r₂ = +0.005 at small q.
- **Transverse/time grid 12³**, with k and −k paired (W is real).
- **Faster determinant.** No square root of M is needed: log|det(S − S† + m)| = log|det(M d − d†M + m M)| − log det M. Development gates against the Stage 2 path (eigenbasis) and the uniform Bloch formula agree to ≤ 6.7e-16 (`results/EX-GC127/stage2b/gates.json`).
- **Amplitudes** 0.05, 0.2, 0.5 (three, for cost). Pure-gauge shear and the TT wave are as in Stage 2. LNO is by cell shape on the same box.

## Gate (before the scored phase)

- **G0:** the TT wave's LNO cost at A = 0.05 must be positive. Phase 1 computes the flat box, the TT 0.05 configuration and its cube shapes. If G0 fails, phase 2 does not run, and the study is reported as unresolved.

## Frozen forecasts (as in Stage 2, one box)

| | Forecast | Pass if |
|---|---|---|
| N1 | Linear limit: the gauge mode is nearly free | \|R(0.05)\| ≤ 0.03 |
| N2 | Nonlinear: the breaking does not grow with amplitude | \|R(A) − R(0.05)\| ≤ 0.02 for A = 0.2, 0.5 |
| N3 | The physical wave costs positive action | ΔW_LNO(TT) > 0 at all A |

Here R(A) = ΔW_LNO(gauge)/ΔW_LNO(TT).

**Reported, not scored:**
- ΔW_LNO(TT)/A² against A. For metrics exp(fσ) that depend on one coordinate, Einstein–Hilbert gives a cost exactly ∝ ∫f′², so in the EH regime this ratio should be nearly constant.
- Raw costs.

**Frozen reading.** As in Stage 2. If N1–N3 pass, the Hodge-coupled counted vacuum keeps its coordinate freedom at large amplitude in the long-wavelength regime. With Stage 1 and locality, its static gravity is then GR at nonlinear strength (Lovelock); the spinor coupling stays to be done.

## Records and protocol

- Driver `src/exgc127s2b.py` (phase 1 and the G0 gate, then phase 2).
- Records `results/EX-GC127/stage2b/records/`.
- Scorer `src/exgc127s2b_score.py`.
- Recompute `src/exgc127s2b_recompute.py`. It regroups the cube shapes by multiplicity and applies the weights after LNO.
- Closure by the PI only.
