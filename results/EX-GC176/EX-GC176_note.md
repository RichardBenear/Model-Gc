# EX-GC176 — Can the substrate supply the bosons that cancel the fermion vacuum term?

2026-12-24 · EXPLORATORY desk screen · Claude · CVM, our construction · PI CLOSED 2026-12-24 03:35 UTC ("close 176 and 177").
[Plan](../../spec/EX-GC176_plan.md) (committed before the go-ahead "go ahead with your 176 plan", Richard, 2026-12-24
00:34 UTC). Code: `src/exgc176a.py` → [A_results.json](A_results.json); `src/exgc176b.py` → [B_desk.json](B_desk.json),
[B_lattice.json](B_lattice.json), `records/`; recompute `src/exgc176_recompute.py` → [recompute.json](recompute.json).
Cost about 0.33 cloud core-h of the 0.4 cap (see Deviations).

## Conclusion
- **Part A, event wobble: a surprise, but tuned.** Each event's four displacement modes, held by springs whose rest
  lengths stay fixed, cancel the Wilson fermion's uniform-shear vacuum term with the right sign. The share reaches 95-102%
  when the face-diagonal springs are twice as stiff as the nearest-neighbour ones. I forecast this could not happen
  (FA1 failed). The match is one free stiffness ratio fitted to one number, though. The ratio needed shifts with the
  fermion mass (2.40 at m = 0.3, 1.87 at m = 0.6, post hoc), and the springs have no mass of their own. So this is
  not the exact identity GC174X has. Springs that relax to the current geometry add to the fermion term (-44% to
  -79%), the wrong direction.
- **Part B, twist-charged ring bosons: closed.** No twist charge gives attractive gravity. The stiffness is negative for
  every charge, and zero only when the bosons copy the fermions exactly (odd charge). The lattice spot check agrees
  with the supertrace rule to 3%.
- **What follows.** Part A passes the plan's gate for a follow-up. On a random (Delaunay) substrate every edge is alike,
  so a uniform spring network has no stiffness ratio to tune and gives a single prediction. That is the clean test of
  idea 1.

## Part A results (4D lattice, uniform shear a = (e^eps, e^-eps, 1, 1); R = spring share of the fermion term)
| rule | k2/k1 | R (m = 0.3) | R (m = 0.6) |
|---|---:|---:|---:|
| fixed rest lengths | 0.5 | +0.176 | +0.189 |
| fixed rest lengths | 1 | +0.683 | +0.732 |
| fixed rest lengths | 2 | **+0.953** | **+1.021** |
| relaxed rest lengths | 0.5 | -0.442 | -0.473 |
| relaxed rest lengths | 1 | -0.592 | -0.634 |
| relaxed rest lengths | 2 | -0.736 | -0.789 |

L = 16 shown; L = 12 agrees to 4e-4. Fermion c = -1.883 (m 0.3) and -1.758 (m 0.6) per site. Post hoc (L = 12,
fixed rule): R = 1 at k2/k1 = 2.40 (m 0.3) and 1.87 (m 0.6); R = 1.09 at 4 and 1.16 at 8, so it levels off.
Control A0, four free scalars on the fermion's spin-free operator: R = 1 exactly.

Likely reason (a reading, not checked separately): with fixed rest lengths, shear stretches some springs and
compresses others, and that pre-stress makes the network's shear term opposite in sign to the fermion's. With relaxed
rest lengths there is no pre-stress, only turning bond directions, and the term has the same sign as the fermion's.

## Part B results (ring tower, t = 0.5; K = 0.0179 x STr m^2 ln m^2, GC172 convention)
| n | K(q=0) (GC172) | K(1/4) | K(1/2) | K(3/4) | K(1) |
|---:|---:|---:|---:|---:|---:|
| 4 | -2.50e-3 | -1.88e-3 | -9.53e-4 | -2.55e-4 | 0 |
| 8 | -5.97e-4 | -4.45e-4 | -2.25e-4 | -5.99e-5 | 0 |
| 16 | -1.48e-4 | -1.10e-4 | -5.54e-5 | -1.47e-5 | 0 |

Symmetric about q = 1; q = 2 equals q = 0. All lattice-scale terms cancel for every q (STr m^2p = 0 for p < n, to
1.3e-15). Lattice spot check (q = 1/2, n = 8, L = 24, GC172 engine): K = -2.172e-4 against the rule's -2.248e-4,
ratio 0.966.

## Forecasts (frozen in the plan)
- FA1 |R - 1| > 0.3 everywhere: **fail** (fixed rule reaches 0.95-1.02 at k2/k1 = 2; also 0.68-0.73 at 1).
- FA2 R changes > 20% between m 0.3 and 0.6: **fail** (it changes 7%; the fermion term itself changes only 7%).
- FA3 R changes > 20% across k2/k1 for at least one rule: **pass** (both rules).
- FB1 STr m^2p = 0 for p < n: **pass** (1.3e-15).
- FB2 K(q) <= 0 for all q, zero only at odd q: **pass** (5 ring sizes, 17 charges).
- FB3 K(q)/K(0) within 15% of (1 + cos q pi)/2 for n >= 8: **fail** (33% off at q = 1/2). The second harmonic is
  not negligible: Fourier coefficients fall as 1/l^3 (ratios 0.12, 0.035) with the same sign, so
  K(1/2)/K(0) = (1 - 2 x 0.125)/2 = 0.375, as found. The sign argument behind FB2 is unaffected.
- FB4 lattice/rule ratio in 0.8-1.2: **pass** (0.966).

## Recomputation
- A: dense real-space operators on L = 4 (spring Hessian from explicit neighbour lists; Wilson-Dirac D0 with explicit
  gammas and antiperiodic boundaries) match the momentum formulas to 2e-15, at eps 0 and 0.02. The dropped spring
  modes are the four translations (|eigenvalue| < 5e-14).
- B: K(q) from the Fourier series of the tower sum matches the direct mass sums to 2e-9 (q != 0) and 8e-6 (q = 0, the
  cusp converges slowest with 200 harmonics).

## Deviations
- The first B3 attempt ran multi-threaded (numpy imported before the GC172 engine set one thread). One mass was done
  at 0.070 core-h; it was stopped and restarted single-threaded (0.025-0.035 core-h per mass). The completed record is
  kept. The stopped attempt's CPU is estimated at about 0.05 core-h. Total about 0.33 core-h, under the 0.4 cap.
- B3 used L = 24 only (stated in the plan).

## Limits
Regular hypercubic lattice, central springs, one strain shape. A cubic lattice has two independent shear moduli; only
the axis-aligned one was tested, because the regular-lattice fermion has no natural off-diagonal strain. The springs
are massless (translation Goldstone modes), so the match cannot hold at every mass. Part B uses GC172's
Dirac-Kahler stand-in sea for each ring mode.
