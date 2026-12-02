# EX-GC75 — a bound knot as the gravitating body (results)

2026-11-29 | EXPLORATORY | PI CLOSED 2026-12-02 (Richard: "close 75-81.") | Claude | Plan `spec/EX-GC75_plan.md` (PI go-ahead 17:30 UTC). Cloud container, Linux, Python 3.13, numpy 2.x. About 1.8 core-h against a 2 core-h cap. Our construction; not LaViolette's Model G and not Chain Theory. The Skyrme knot is a reference matter model, not Model Gc.

## Conclusion first

- **The knot's lapse charge is GR's ρ + 3p, and the lattice's stress excess shrinks as h².** At rest Q/E = 1.0640 (h = 0.2) and 1.0362 (h = 0.15). Their ratio, 0.565, is the h² ratio 0.5625.
- **The source-balance λ\* for the knot goes to 4 as h → 0.** Using 69's relation λ\* = 4/η with the knot's measured Q and J:
  - λ\* = 4.186 at h = 0.2 and 4.104 at h = 0.15 (u = 0.2), almost independent of speed;
  - λ\* − 4 scales as h² (ratio 0.56), so extrapolating gives 4.00.

  For the free packets of 66–74 the same relation gave values that never approached 4. This is a prediction for the pair test (K3), not a pair measurement.
- **K2, one moving knot with its own fields:**
  - its fields follow its charge;
  - it moves at the clock-slowed coordinate speed (0.196 against 0.199 for the control, the N ≈ 0.975 slowing);
  - it loses 0.6% of its momentum in the first 4 time units, while the fields relax from an initial guess that was not self-consistent, and then holds steady.

  P4, P5 and P6 fail as registered. Two plan flaws: the field predictions ignored the box wall at 12, and the drag bound did not allow for the relaxation.
- **K3 pilot:** a coupled pair costs about 1600–2000 cloud core-s per time unit. A full K3 at h = 0.2 and T = 10 would be about 15 cloud core-h (about 35 on the PI's PC).

## Scores (registered, not re-scored)

| | Quantity | Prediction | Result | |
|---|---|---|---|---|
| P1 | rest Q/E, h = 0.2 / 0.15 | 1.0640 / 1.0352 ± 0.001 | 1.0640 / 1.0362 | PASS (h = 0.15 inside the band by 3e-5) |
| P2 | J/(γuE₀), u = 0.1–0.3 | 1.000 ± 0.005 | 1.0127–1.0152 (h = 0.2), 1.0077–1.0089 (h = 0.15) | **FAIL** |
| P3 | Q/(γE₀), u = 0.2, h = 0.2 | 1.103 ± 0.005 | 1.1039 | PASS |
| P4 | r(1 − N), r = 3–10: constant to 2%, = κQ/4π to 1% | — | r(1 − N) falls from 0.0107 (r = 3) to 0.0054 (r = 8); log slope −1.8; ratio 0.55–0.64 | **FAIL** (box wall; see D2) |
| P5 | shift far field λκJ/4π to 3%; fore/aft within 2% | — | ratio 0.52–0.59; fore/aft 1.05, 1.05, 1.02, 0.91 at 3–6 | **FAIL** (box wall) |
| P6 | speed change, coupled minus control, below 1e-4 | — | −7.8e-4 | **FAIL** |

- **P1.** The h = 0.15 value sits 0.00097 above its prediction because the rebuilt rest state differs slightly from 26E2's (C3, D1).
- **P2.** The momentum lies between dust (1) and the continuum isotropic-stress value 1 + S/3E (1.021 at h = 0.2). 26B3's 1.001 was against the measured centroid speed, not the boost parameter u; I compared with the wrong quantity when writing P2.

## Checks

- **C1 pass.** At N = 1 and β = 0 the new kernel matches 26E1 to 7e-15 (acceleration), 1.3e-12 (E₄) and 3e-14 (H).
- **C2 pass.** The site charge matches a finite difference of H at fixed canonical momentum to below 7e-8 relative, at 5 sites.
- **C3.**
  - h = 0.2 reproduces 26E1 exactly.
  - **h = 0.15 fails:** E agrees to 2e-6, but E₂ and E₄ differ from 26E2's PC run by 6e-4 each (D1).
- **C4 pass.** In a frozen non-uniform N and β, energy is conserved to 2e-11 over T = 2, which tests the shift coupling and the weights together.

## Deviations

- **D1.** The h = 0.15 rest state was rebuilt in the cloud. Its optimiser path differs from 26E2's PC run, and the energy is flat along the scale direction, so the E₂/E₄ split moved by 1e-3.
  - A post hoc 700 extra iterations (`converge.json`) give Π = 0.0639 (h = 0.2) and 0.0358 (h = 0.15), against 0.0640 and 0.0362 used.
  - So Π carries an uncertainty of about 4e-4 at h = 0.15. The h² reading holds with either value.
- **D2.** The rest-formation run (K2rest, T = 12) was stopped at t ≈ 1 to stay under the cap; its cost is counted. P4 was read on the moving knot at t = 8 instead.
  - Both P4 and P5 used free-space 1/r predictions, but the field box has zero walls at 12. That is a plan flaw: 74 had just shown the box matters.
  - Post hoc, the end-to-start field ratios track the charge: 1 − N rises by 1.04–1.05 at r = 2–4, while Q rose by 1.028 as the knot sat in its own well. The shift falls by 0.92–0.95, as the N²-weighted source does.
- **D3.**
  - The shift field is on sites with source N²P (the plan said PN2 on links).
  - The lapse charge drops the O(β) term at fixed canonical momentum, which is O(κ²).
- **D4.** The K3 pilot ran to T = 0.1 (10 steps), not 0.5. That was enough for timing.

## Readings (post hoc, not scored)

- **Field relaxation.** The initial fields came from a linear solve with N = 1 sources. The well then deepened (N_min 0.9762 → 0.9733 by t = 4, then back to 0.9744), and the knot's momentum fell 0.6% over that time and then stayed flat (0.24354 → 0.24370 over t = 4–8).
- **Speeds.** Coupled speeds over 2-unit windows were 0.1978, 0.1962, 0.1957 and 0.1959; the control's were 0.1997, 0.1995, 0.1994 and 0.1991. So the loss is front-loaded and there is no steady drag at the 3e-4 level. A cleaner test needs self-consistent initial fields.
- **Coordinate speed.** The coupled knot's coordinate speed is 0.984 of the control's, which is the lapse slowing of its own well (N ≈ 0.975 at the core).
- **Speed independence.** λ\*_knot changes by less than 0.01 from u = 0.1 to 0.3.

## Recompute

`src/exgc75_recompute.py` uses NumPy orientation sums, not the C++ kernel. It reproduces every K1 Q, J and λ\* to 1e-13. Least-squares A/r fits and log-log slopes (−1.83, −1.74) confirm the wall-shaped profiles. Shared with the main path: the rest states, 26B boost and 26B2 stencil definition.

## Next (for the PI)

K3, the pair test of λ\* → 4, is the decisive step. Making it affordable needs:
- self-consistent initial fields, by iterating the solve in the well as 52 did;
- a larger field box, or an analytic far-field boundary;
- probably T ≈ 6.

Rough cost is 10–15 cloud core-h at h = 0.2, so it belongs on the PC.

## Files

- Code: `src/exgc75.py`, `src/exgc75_stencil.cpp`, `src/exgc75_summary.py`, `src/exgc75_recompute.py`, `src/exgc75_converge.py`.
- Records: `results/EX-GC75/*.json`.
