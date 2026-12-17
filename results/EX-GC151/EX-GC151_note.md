# EX-GC151: graviton-mass check and relaxed points — result (EXPLORATORY, PI's PC)

CVM, our construction. Plan `spec/EX-GC151_plan.md` (frozen before the run, PR #200). Richard merged the plan and ran
it on his PC; no cap was stated in words (15 PC core-h was requested). Claude: all roles. Closure: PI only.

## Result
**G1 PASS, G2 FAIL, G3 FAIL (frozen decision: "relaxed points still carry a shape; report").**

| point set | uniform squeeze `uni` (mean +- SE) | D (mean +- SE) | n |
|---|---|---|---|
| Poisson (P) | +0.51 +- 0.76 | +0.80 (EX-GC149, pooled) | 4 |
| hard core rmin 0.85 (H085) | **+15.97 +- 0.38** | -0.31 +- 0.04 (EX-GC149) | 6 |
| relaxed (R) | -1.51 +- 1.34 | **+0.38 +- 0.40** | 6 |

- **G1 PASS:** the uniform volume-preserving squeeze costs +15.5 +- 0.9 more on the fixed hard-core points than on
  Poisson points (18 SE). The fixed-spacing points carry a graviton-mass-like term, as suspected. It cancels in D.
- **G2 FAIL:** relaxed minus Poisson = -2.02 +- 1.54 (1.3 SE, so the 3-SE clause passes), but |-2.02| exceeds the
  frozen 0.1 x H085 shift (1.55). The fail is set by noise: the relaxed value is -0.13 +- 0.10 of the H085 shift,
  consistent with no mass term and at least ~80% below H085.
- **G3 FAIL:** D(R) = +0.38 +- 0.40 is not negative. It lies 1.7 SE above H085 (-0.31) and 1.0 SE below Poisson (+0.80).
- Relaxed points are about as sliver-free as H085 (q < 0.03: 0.24% vs 0.22%).

## Plain reading
Fixing the spacing in coordinates does build in a preferred shape, and it is large. Points that relax in the rippled
geometry remove nearly all of it, but with these 6 samples they do not show the Einstein sign clearly either. The
relaxed samples are about 7x noisier per sample than the hard-core ones (sd of D 0.97 vs ~0.10; sd of uni 3.3 vs
0.9); the cause is not identified (candidates: incomplete relaxation after 150 steps, or the points' own motion adding
a sample-dependent term). So this run cannot say whether the restored sign in EX-GC149/150 came from evenness or from
the built-in shape; the central value leans toward the shape.

## Budget (disclosed overrun)
31.04 PC core-h, about 2x the 15 requested. Relaxed samples took 3.7-5.7 PC h each against ~1 h estimated (the
geodesic relaxation is repeated for every one of the 9 builds per channel); H085 and P samples took ~0.2 h each.
There was no in-run stop. Peak memory 1.6 GB. Platform Windows-11, Python 3.13.2, numpy 2.2.4, scipy 1.16.1.

## Checks
`src/exgc151_recompute.py` rebuilds uni and D from the per-flavour records: differences 0.0. Scores in `scores.json`.

**PI CLOSED 2026-12-17 23:05 UTC (Richard: "close gc150 to 153").**
