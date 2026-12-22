# EX-GC170 Stage D0 — the ring/twist vacuum with no regulators (EXPLORATORY)

2026-12-22 · Claude · plan [spec/EX-GC170_plan.md](../../spec/EX-GC170_plan.md) section 7 (frozen before any D0 record)
· go-ahead Richard 20:40 UTC ("go ahead with D0"), cap 0.3 cloud core-h, **used 0.294** (own stop 0.27 was passed
during the parallel bag searches) · status: done, **PI CLOSED 2026-12-22 (21:21 UTC, "close D0")** · Our construction.

## Result in one paragraph
**Without the regulators the ring vacuum is healthy, but the bag is gone on every ring tested (4-20 sites).** The bare
ring field still picks the mass-giving half-turn twist on all ten rings (4-24 sites), and the twist field is stable
(positive stiffness everywhere, also on the 4- and 8-site rings where the regulators had made it negative). But the
twist field is now **20-28 times stiffer** than with the GC166-169 regulators, and reversing the twist costs 1.05-6.4
times more. Eight trapped fermions cannot pay for such a hole: the best profile on every ring is the uniform vacuum
(centre twist 0.9998-1.0000 pi, energy within 2e-6 of eight free fermions; the separate recomputation finds no binding
either). So the regulators were not merely suppressing the twist energy: they were cancelling about 96% of the twist
field's stiffness, and that softness is what let the GC165-169 bag form. The bag was a product of the regulators.

## Scores (frozen, not re-scored)
| item | forecast | result | score |
|---|---|---|---|
| F1 | V(theta) minimum at pi, all 10 rings | 10/10 | pass |
| F2 | Z(pi) > 0, all 10 rings | 10/10 (7.5e-5 to 2.4e-3) | pass |
| F3 | V(0) - V(pi) above set B, 8 rings with set B tables | 8/8 | pass |
| F4 (main) | no N = 8 bag on searched rings n >= 10 | none on 10, 12, 16, 20 | pass |
| F5 | weight of any bag | no bag | not applicable |
| G1 | closed form vs GC164 explicit mode sum, 1e-5 | max 9.5e-8 | pass |
| G2 | Pi(0) vs finite-difference V'', 1e-4 | n 4 pass; n 12 pi 1.1e-4, pi/2 3.0e-2; n 24 3.0e-2, 0.67 | **fail** |
| G3 | Z(pi) Grid(128,32) vs (192,48), 1e-3 | n 4, 12 pass; n 24 2.9e-3 | **fail** |
| G4 | optimum off the profile clamp | no clamped optimum | pass |

G2/G3 readings: the kernel grid cannot resolve Pi(0), the tiny theta curvature (it falls as r^n), on long rings. The
bag energy does not use Pi(0): it takes V from the closed-form tables (G1 checks them to 1e-7) and Z, whose
long-ring error is 0.3%. Z is 20-28 times the set B value, so a 0.3% error cannot change the verdict.

## Numbers (light field only, t = 0.5, per ring site)
| ring n | V(0) - V(pi) | x set B | Z(pi) | x set B | best N = 8 ratio E/(8 m_inf), rho 0.868 |
|---:|---:|---:|---:|---:|---:|
| 4 | 1.98e-4 | (set B < 0) | 2.45e-3 | 23.0 | 0.9999994 |
| 6 | 2.22e-5 | - | 1.13e-3 | - | 0.9999979 |
| 8 | 4.99e-6 | (set B < 0) | 6.46e-4 | 27.8 | 0.9999982 |
| 10 | 1.60e-6 | - | 4.18e-4 | - | 0.9999987 |
| 12 | 6.32e-7 | 6.4 | 2.92e-4 | 28.4 | 0.9999992 |
| 14 | 2.90e-7 | 2.3 | 2.16e-4 | 26.9 | not searched |
| 16 | 1.48e-7 | 1.6 | 1.66e-4 | 25.3 | 0.9999998 |
| 18 | 8.19e-8 | 1.3 | 1.32e-4 | 23.7 | not searched |
| 20 | 4.82e-8 | 1.16 | 1.07e-4 | 22.4 | 1.0000000 |
| 24 | 1.93e-8 | 1.05 | 7.46e-5 | 20.4 | not searched |
Bound means a ratio below 0.999. The rho 1 and N = 4 jobs were frozen to run only after an N = 8 bag at rho 0.868, so
they did not run. Recompute (different spline, Simpson, shooting level) at rings 4/10/16: 1.0000007, 1.0000015,
1.0000004, all unbound. The 1e-6 offsets from the engine are the free level's discretization.

## What it means
- **The ring sector does not need regulators.** Twist selection, finiteness and stability of the twist field all hold
  without them. The short-ring problems (negative stiffness, vacuum flip) were caused by the regulators.
- **The 164-169 particle does not survive.** It existed only because the signed regulator sum made the twist field
  very soft. A particle in a regulator-free version needs another localization mechanism. This fits the plan's
  options 1b and 3, where theta = pi is fixed by geometry and cannot be reversed anyway.
- The weight result of GC169 (von Laue) is not affected: it never depended on the regulators. It now has no object to
  apply to.
- Not addressed: the gravity-side jobs of the regulators (vacuum energy, G, ghost test).

## Method and reproducibility
`src/exgc170_d0.py` (A n: tables; S n: searches; G: gates), `src/exgc170_d0_recompute.py`, `src/exgc170_d0_score.py`.
The engines are GC165-168's, with `exgc166.fields` replaced by the light field. Records: `d0_tables_n*.json`,
`d0_search_n*.json`, `d0_gates.json`, `d0_recompute.json`, `d0_score.json`. Set B comparison values come from the
committed GC166 (n 4/8/16), GC168 (12/14/18/20) and GC167 (24) tables. Platform: Linux cloud container, Python
3.13.18, numpy 2.5.3, scipy 1.18.1, 3 processes in parallel. CPU: tables 0.07 core-h, searches 0.22, gates 0.006.

## Deviations
- Own stop (0.27) was passed (0.294). The parallel searches were already running when the total crossed it. The cap
  of 0.3 was not exceeded.
- G2 and G3 fail as written (resolution of the tiny theta curvature on long rings). Recorded, not re-scored.
