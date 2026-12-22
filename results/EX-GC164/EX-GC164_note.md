# EX-GC164 — Does the counted vacuum give fermions a mass through a twist on an internal ring? (EXPLORATORY)

2026-12-22 · Claude · cap 0.5 cloud core-h, used about 0.03 · [plan](../../spec/EX-GC164_plan.md) · status: done,
PI CLOSED 2026-12-22 (02:56 UTC, "close 164, 165, 166") · Our construction. Origin: Heim theory review (mass as an internal cyclic process; extra
coordinates that are not yardsticks). Heim's equations are not used.

## Answer
**Yes, on the ring we supplied: the signed, paired vacuum always chooses the half-turn twist, which removes the
massless mode, and the resulting mass falls universally if the ring hops are counted with one tick (weight N).**
Every tested ring (n = 2 to 32 sites, hop t = 0.5 and 1, two regulator sets) has its unique minimum at theta = pi.
The lightest fermion then has mass 2t sin(pi/2n), about pi t/n, with no added attraction and no threshold coupling,
unlike EX-GC159 P20/P25. Counting the ring hop like a spatial link (weight N squared) doubles the clock response
(ratio 2.005) and breaks universal fall, so Heim's "not a yardstick" property is required.

What this does **not** show: the ring size n and hop t are inputs and set the mass scale; the twist energy is tiny
(it falls like 1/L^4 with ring circumference L = n/t, and the regulators suppress it further on short rings); the
result is a uniform mass, not a localized particle; the twist is a new field whose own stiffness and dynamics were
not computed. Choosing theta = pi is equivalent to an antiperiodic ring; the vacuum makes that choice rather than us.

## Scores (frozen forecasts)
| Item | Forecast | Result | Score |
|---|---|---|---|
| F1 | Light field, deconstructed ring: minimum at pi for all n, t | 18/18 | pass |
| F2 | Naive ring: pi for even n, pi/2 for odd n | 18/18 | pass |
| F3 | Pure-hop control flat in theta (1e-12) | flat | pass |
| F4 | Paired PV regulators: unique minimum at pi, V(pi) < V(0) | 36/36 | pass |
| F4b | Suppression ratio within a factor 2 of the 5D continuum estimate for L >= 4 | 24/32; 8 misses at L = 4-12, lattice 2-6x more suppressed | **fail** |
| F5 | Clock derivative / kinetic mass: weight N -> 1 (1%), N^2 -> 2 (2%) | 1.0024, 2.0048 | pass |
| G1 | Main path vs closed form, 1e-9 relative | algebra (same 4D grid) agrees to <= 4e-8 relative (round-off in differences of large sums, absolute <= 1e-13); vs analytic-4th main path <= 4.7e-6 (64-node 4th direction at n = 32) | **fail as written** (round-off and quadrature, not a disagreement) |
| G2 | Quadrature 48 vs 64 <= 1e-3 | 5e-8 | pass |
| G3 | Uniform 40^4 midpoint path within 2% | light and set A <= 0.75%; set A/2 3.1-4.4% | **fail**; post hoc 56^4 cuts A/2 to 0.8-1.2%, so grid error |

## Numbers (paired regulators, Delta = V(pi) - V(0) per 4D cell per ring site)
| t | n | L | light Delta | set A Delta | ratio A | continuum A | mass at pi |
|---|---|---|---|---|---|---|---|
| 1 | 2 | 2 | -1.09e-1 | -3.49e-4 | 3.2e-3 | 1.1e-2 | 1.414 |
| 1 | 4 | 4 | -2.77e-3 | -1.32e-4 | 4.8e-2 | 9.5e-2 | 0.765 |
| 1 | 8 | 8 | -7.74e-5 | -2.41e-5 | 0.31 | 0.46 | 0.390 |
| 1 | 16 | 16 | -2.35e-6 | -1.90e-6 | 0.81 | 0.92 | 0.196 |
| 1 | 32 | 32 | -7.30e-8 | -7.27e-8 | 0.996 | 1.000 | 0.098 |
Full table: `exgc164_score.json` (both t, both sets, unpaired diagnostics, curvature at pi).

## Diagnostics (unscored)
- **Odd-in-mass effect again.** Unpaired +M regulators move the minimum away from pi (to 0, or near it) in 20 of 36
  cases, all on rings with L <= 12; unpaired -M keep pi. So on short rings the answer depends on the regulator sign
  unless +M/-M are paired (the GC152-153 rule).
- With pairing, the regulators never reverse the light field's choice, as the 5D continuum estimate said (its
  regulator factor is positive for all L because STr 1 = M^2 = M^4 = 0 cancels the polynomial part).

## Method
`src/exgc164.py` (main: explicit ring-mode sum, P20's Whitney 4D operator, analytic 4th-momentum average, 3D
Gauss-Legendre order 64 with symmetric nodes, theta step pi/16). `src/exgc164_score.py` (scorer and 5D continuum
estimate). `src/exgc164_recompute.py` (separate path: closed-form ring product ln|1-(s r)^n e^{i theta}|^2 on an
explicit 4D grid and a uniform 4D midpoint grid; F5 from P20's dispersion). Shared dependencies: numpy, the plan's
definitions, P20's dispersion formula. Commands: `python src/exgc164.py`, `python src/exgc164_score.py`,
`python src/exgc164_recompute.py`. Platform: Linux cloud container, Python 3.13.18, numpy 2.5.3, scipy 1.18.1.
CPU: main 45 s, recompute 14 s, scorer seconds.

## Deviations
- G1 tolerance 1e-9 was set too tight for differences of sums of ~n logs; the comparison it was meant to make
  (algebra) agrees to round-off. The closed form also needs an explicit 4th-momentum grid, so main vs closed form
  differs at the quadrature level (<= 4.7e-6). Recorded as a fail, not re-scored.
- The main 3D order was set to 64 (plan named 48/64 only for G2).
- Post hoc 56^4 grid for G3 (unscored).

## Next, if wanted
What fixes t and n (could a ring be the counted clock itself, or a small internal space whose size the vacuum also
selects?), the twist field's own stiffness (to see whether it is a short-range scalar), and a localized excitation.
