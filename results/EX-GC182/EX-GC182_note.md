# EX-GC182: does the random substrate's induced G match its entanglement, 1/(4G) = η? (EXPLORATORY, desk)

**PI CLOSED 2026-12-24 17:59 UTC ("close gc182").**

Date 2026-12-24. Go-ahead: "go ahead" (Richard, 17:02 UTC, after Claude proposed this test at EX-GC181's closure).
The LOG row with frozen forecasts and the engine were committed before the run (388b3bdf). Amendment 1 was committed
before its rerun (6d78eed6). CVM project, our construction.
- Code: `src/exgc182.py` (run, amend), `src/exgc182_score.py`, `src/exgc182_amend_score.py`, `src/exgc182_recompute.py`.
- Records: `EX-GC182_results.json`, `EX-GC182_amend1.json`, the two score files, `EX-GC182_recompute.json`.
- Cost about 0.85 cloud core-h in all (0.24 run, 0.39 amendment, about 0.2 recompute) against our own stop of 1.5.

## Conclusion first

**The substrate gravitates attractively and the same in every direction, but its entanglement is about twice its
induced 1/(4G).** On the random substrate of EX-GC181, one positive-norm scalar with no PV partners induces a positive
static stiffness for gravitational ripples (TT). It is the same for both polarisations to 3 % ± 2 %. Its 1/(4G) is
0.0170, against the entanglement per area η = 0.0330 from EX-GC181, so η · 4G = **1.94** (samples 1.86–2.02).
Jacobson's identity, entanglement per area = 1/(4G), therefore fails by a near-constant factor of about 2 on this
substrate. On the cubic grid it fails worse and depends on direction. The two polarisations there differ by 49 %, and
η · 4G is 0.34–0.44 depending on the cut's orientation.

So the random substrate gives **one** isotropic, positive G from the response and **one** isotropic η, but they are not
the same number. Jacobson's route needs them equal. A factor of 2 between the regulator-dependent (cutoff) parts is the
kind of mismatch GC38A found on the Y1 lattice (2.0–4.8). It is not obviously a fixed universal constant; one mass and
one box only.

## Frozen forecasts (scored as registered, `EX-GC182_score.json`)

| forecast | registered result (ε 0.02) | verdict | after Amendment 1 (ε → 0) |
|---|---|---|---|
| F0: B > 0 (attractive), both polarisations, random and grid | all positive | PASS | all positive |
| F1: random cross/plus − 1 within 3 SE of 0 | +8.6 % ± 5.6 % | PASS | +3.3 % ± 2.1 % |
| F2: random η·4G in [0.8, 1.25] | 4.64 | **FAIL** | 1.94 (still fails) |
| F3: grid \|cross/plus − 1\| > 10 % | −54 % | PASS | −49 % |
| F4 (reading): uniform term per volume / ε² | random 0.56, grid 0.37 | reported | — |

## Amendment 1: a design flaw found by the recompute (post hoc, disclosed)

The recompute at ε 0.01 changed P/ε² by 69 % (random) and 12 % (grid) for n = 1. The cause is the large uniform
"graviton-mass" term of the **fixed** mesh (about 0.56 per unit volume, against a k² signal of about 2e-4). Its ε⁴
remainder does not cancel in the phase pair (⟨cos⁴⟩ + ⟨sin⁴⟩ ≠ 1), so it leaks a k-independent piece into the fit.
The frozen scoring used ε 0.02 only, so the registered B is biased low. That doesn't change any verdict; F2 fails
either way.

The amendment reran every case at ε 0.01, and the grid and sample 0 also at ε 0.005. It then extrapolated
P(ε)/ε² to ε → 0 by Richardson. The extrapolation is stable: B from (0.01, 0.005) equals B from (0.02, 0.01) to 1e-4
(grid and sample 0). The registered scores are kept unchanged above.

## Checks

- **Separate recompute.** It assembled the per-tet metric by mapping vertices with g^(1/2), and took E0 from the
  generalised eigenproblem (K + m²M, M). It agrees with the engine to about 1e-8 relative at ε 0.02 (grid and
  sample 0). The flat Kuhn-tet stiffness equals the 7-point Laplacian to 9e-16, so the grid entropy of EX-GC181 and
  this grid use the same operator.
- The ε dependence above was found by this recompute.

## Limits

- **The uniform term is large because the mesh is fixed.** The triangulation does not re-form when the metric changes.
  This is GC177's elastic-memory term (0.585 per vertex there), and GC137 found it absent when the Delaunay mesh is
  rebuilt in the deformed metric. The k² coefficient is extracted with that term subtracted, but a rebuilt mesh could
  change B as well.
- One scalar, one mass (0.5), one box (L 16), k = 0.39 and 0.79. B comes from a two-point fit with a k⁴ term that is
  not small at n = 2.
- Static (space-only) stiffness. The real-time issues of EX-GC180 are not addressed.
- η comes from EX-GC181's open-ball geometry. B comes from a periodic box. Both use the same field, mass, density and
  discretisation.

## Reading

Both ingredients of the entropy route are positive and isotropic on the random substrate, but they disagree by a
factor of about 2. Two things would show whether that factor is meaningful or a regulator accident:
- whether it stays the same for other masses and densities;
- whether it changes when the mesh is rebuilt in the deformed metric, which removes the uniform term.
