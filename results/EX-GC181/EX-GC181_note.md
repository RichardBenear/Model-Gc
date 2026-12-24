# EX-GC181: physical vacuum entanglement per area on a random substrate vs the cubic grid (EXPLORATORY, desk)

**PI CLOSED 2026-12-24 17:02 UTC ("close 181").**

Date 2026-12-24. Go-ahead: "close 180 and do the 1 check" (Richard, 16:09 UTC). This is check 1 of the entropy-route
note `spec/EX-GC180_entropy_route.md`. The LOG row with frozen forecasts, and the engine, were committed before the run
(6e54dfb4). CVM project, our construction. Code `src/exgc181.py`, `src/exgc181_score.py`, `src/exgc181_recompute.py`;
records `EX-GC181_results.json`, `EX-GC181_score.json`, `EX-GC181_recompute.json`. Cost 0.48 cloud core-h against our
own stop of 1.0.

## Conclusion first

**On the random substrate the physical vacuum's entanglement per area is isotropic to about 2 %, and it self-averages.
On the cubic grid it depends on the cut's orientation by 30 %.** All four frozen forecasts pass. So the entropy
(Jacobson / Padmanabhan) route has what the response route lacked: a positive G from a positive-norm field alone (no PV
partners) that does not depend on direction, on a substrate with no built-in directions.

Two cautions keep this modest. First, the mean is isotropic **by symmetry** on a statistically isotropic substrate. The
non-trivial parts are that it self-averages (a well-defined local η for one sample) and the contrast with the grid.
Second, this is the entropy coefficient only. Jacobson's argument also needs this η to be the G with which matter
gravitates. Nothing here tests that.

## Results (one massive scalar, m 0.5, unit point density, half-ball cuts of area πR²)

| | R | S/(πR²) [100] | [110] | [111] | anisotropy [111]/[100] − 1 |
|---|---|---|---|---|---|
| random (16 samples) | 8 | 0.0544 | 0.0543 | 0.0564 | +3.7 % (differences within 1 SE) |
| random (12) | 10 | 0.0516 | 0.0505 | 0.0515 | −0.0 % |
| random (8) | 12 | 0.0469 | 0.0472 | 0.0489 | +4.3 % (1.5 SE) |
| cubic grid | 8 | 0.0224 | 0.0247 | 0.0292 | **+30.8 %** |
| cubic grid | 10 | 0.0217 | 0.0251 | 0.0290 | **+33.5 %** |
| cubic grid | 12 | 0.0210 | 0.0243 | 0.0271 | **+29.0 %** |

Fit S/(πR²) = η + 2c/R (rim term c):
- **Random:** η = 0.0330, 0.0333 and 0.0336 for [100], [110] and [111], a spread of 1.9 %.
- **Grid:** η = 0.0185, 0.0241 and 0.0236, a spread of 30 %.

| frozen forecast | result | verdict |
|---|---|---|
| F1: random mean(S_n − S_100) within 2 SE of 0, n = 110, 111, every R | largest 1.5 SE ([111], R 12) | PASS |
| F2: random sd of S/A falls with R, sd(R12)/sd(R8) in [0.4, 0.9] | 0.50 | PASS |
| F3: grid \|S_111/S_100 − 1\| > 2 % at every R | 29–34 % | PASS |
| F4 (reading): η random vs grid | 0.033 (isotropic) vs 0.018–0.024 (anisotropic) | reported |

**Post-hoc observation.** The sample-to-sample spread of S is about 1 nat at every R (0.93 at R 8, 1.04 at R 12). So
sd(S/A) falls roughly like 1/R² (expected ratio 0.44, measured 0.50), faster than independent surface patches would
give (1/R). The randomness of the points seems to cost almost nothing in the area term.

## Checks

- **Separate recompute** (`EX-GC181_recompute.json`). It uses three different routes: the stiffness rebuilt edge by
  edge from dihedral-angle cotangents; X and P from a matrix square root instead of an eigendecomposition; and the
  entropy from symplectic eigenvalues of iΩΓ_A instead of sqrt(X_A P_A).
  - Grid, R 8: all three orientations agree to ≤ 8e-13.
  - Random sample R 8 s0: stiffness agrees to 3e-7 (near-degenerate tetrahedra), entropy to ≤ 5e-10.
  - R 10 was dropped because the non-symmetric eigensolver took over 10 minutes. The first recompute attempt had the
    cotangent sign flipped, and that bug was in the recompute, not the engine. The engine's local matrix was checked
    against it on a single tetrahedron.

## Deviations and limits

- A scalar, not the counted fermion sea. The entropy route only needs some positive-norm field. Fermions would need a
  spin connection on the random substrate (as in GC137). Not done.
- Open ball with natural boundaries. The rim term is fitted, not removed. Three radii only.
- A single mass. η is cutoff-dominated, as expected for the physical part, and has no continuum target.
- F1 is a symmetry check, as the LOG row said in advance.
- It does not test that 1/(4η) equals the gravitational coupling of matter on the same substrate (Jacobson's
  requirement), nor any of Padmanabhan's dynamics.

## Reading

The one property the entropy route needed from the substrate holds on the random substrate and fails on the grid. This
mirrors GC137's finding that the random substrate lacks the regular grid's uniform (graviton-mass) term. The natural
next test is whether matter on the same random substrate gravitates with G = 1/(4η). That ties the entropy route to the
response route, and it is the point where the earlier random-substrate response studies (GC147–154) ran into trouble.
