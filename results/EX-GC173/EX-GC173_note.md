# EX-GC173 note: feasibility check for an infinitely wide transverse box (EXPLORATORY, method screen)

2026-12-23 | EXPLORATORY | Claude | No frozen forecasts (method and cost screen for a later plan; LOG row before the run).
PI go-ahead 2026-12-23 14:08 UTC ("yes" to "Shall I run that check?"), cap 1 cloud core-h. Used about **0.63 cloud
core-h** (lattice 0.30 in `ledger.jsonl`; continuum 0.19 in `cont_inf.jsonl`; about 0.11 lost to a first, unsymmetrised
continuum run that was stopped; small checks about 0.03). Cloud, Linux, Python 3.13.18, numpy/scipy as in each lattice
record. CVM, our construction. Construction B on the GC155-158 regular points; continuum C as exgc155_cont.

## Result first
1. **The method works in the continuum.** The three transverse directions become an integral instead of a finite
   torus: a composite Gauss rule on the cube |p| <= 6, reduced by the tt1 symmetries (each p_mu -> -p_mu, p0 <-> p1,
   checked numerically). About 3,000 points give R = D / D_EH to 1e-5 (npan 3/4/6: -0.12298/-0.12299/-0.12299 at
   ripple length 8). The cutoff does not matter (Lam 8, z 6: -0.12308). This replaces the 8,000+ blocks GC158
   estimated for a 130-cell box, and the box is truly infinite.
2. **With infinite width the continuum has the Einstein sign at long waves.**

   | ripple length (physical) | 8 | 16 | 32 |
   |---|---|---|---|
   | R, transverse 2 (GC158) | -0.140 | -0.153 | -0.156 |
   | **R, infinitely wide (this check)** | **-0.123** | **+0.333** | **+0.753** (npan 2) |

   R moves toward 1 as the wave gets long compared with the lightest Compton length (k/m_light = 2.6, 1.3, 0.65).
   This confirms GC158's reading that the thin box hid the Einstein sign.
3. **But the lattice does not match the continuum where the wide box gets its weight.** Per Bloch phase theta the
   lattice block corresponds to physical transverse momentum p = 2 theta (a = 1/8, ripple 8 = 64 cells). Even part,
   regulator sum, same normalisation:

   | p (physical) | abs p | continuum | lattice (a = 1/8) | lattice / continuum |
   |---|---|---|---|---|
   | (0.2, 0.3, 0.25) | 0.44 | 0.02524 | 0.03322 | **1.32** |
   | (0.5, 0.6, 0.4) | 0.88 | 0.04444 | 0.04952 | **1.11** |
   | (1.0, 1.2, 0.8) | 1.75 | 0.004959 | 0.005293 | 1.07 |
   | (pi/2, pi/2, pi/2) | 2.72 | 3.266e-4 | 3.228e-4 | 0.988 |
   | (3pi/2, pi/2, pi/2) | 5.2 | -2.3e-7 | 2.3e-6 | (both negligible) |

   The integrand is about 100 times larger at small transverse momentum than at the thin-box momenta (|p| >= 2.7),
   and that is where the lattice runs 7-32% high. On transverse 2 only |p| >= 2.7 occurs, which is why GC157/158
   matched to 0.5%. This also explains GC156's larger gap at transverse 4 (0.09 D_EH). The excess is positive and
   D_EH is negative, so the lattice would sit below the continuum's Einstein value; by how much is not measured.
   The continuum point values are stable to z resolution (zf 4/6/8 agree to 1e-8) and step size (0.04 vs 0.01: 3e-4).

## Cost of the full lattice test
- One lattice point (3 builds x 8 masses, ripple 64 cells) costs about 155 s; combinatorics 181 s and geometry 113 s
  once. A full 3,000-point lattice integral at ripple 8 would be about 130 core-h, and more at longer ripples (the LU
  cost grows with length; GC158: 8/20/41 s at 64/128/256 cells).
- Cheaper route: integrate only the lattice-minus-continuum difference on a coarse rule (the difference is smoother
  away from p = 0, unverified), and use the continuum integral for the rest.
- **Decisive first step:** does the small-momentum excess shrink with spacing? Repeat the three small-p points at
  a = 1/4 and 1/16. If it falls as a^2 it is a discretisation error and the wide-box plan is worth building; if it
  stays, the construction differs from the continuum in the infrared and that is the finding.

## Not done / limits
- Not a scored test. One ripple length (8) for the lattice; five points, no lattice integral.
- Ripple 32 continuum used npan 2 (at ripple 8 npan 2 differed from npan 3 by 3e-4 in R).
- No separate recompute (no verdicts rest on it); the torus mode reproduces the GC158 target (R -0.13991 vs -0.14004).

## Closure
**PI CLOSED 2026-12-23 15:11 UTC (Richard: "close GC173").** He judged this line (wide-box Einstein test of construction B) not worth pursuing now; the suggested spacing check was not run. Work returns to the vacuum-microstructure branch (EX-GC174, ChatGPT/Codex leads the initial part).

## Files
`src/exgc173_cont.py` (continuum, torus and infinite rules), `src/exgc173_lat.py` (lattice per-theta integrand),
`cont.json`, `cont_inf.jsonl`, `cont_points.txt`, `lat_points.jsonl`, `ledger.jsonl`.
