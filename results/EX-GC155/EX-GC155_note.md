# EX-GC155 result: regular-lattice convergence of the construction to the continuum (EXPLORATORY)

CVM, our construction. Run on Richard's PC (Windows 11, Python 3.13.2, numpy 2.2.4, scipy 1.16.1), 3 workers,
6.38 PC core-h (ledger; estimate was 25-40, stop 80). Plan `spec/EX-GC155_plan.md` (frozen, PR #205). Every build had
0 risky vertices. Recompute (own loops) agrees with the scorer to 1e-12.

## Frozen rules
| Rule | Result | Value |
|---|---|---|
| A1 randomness not the cause (regular within 25% of Poisson at s = 1) | PASS | +2.194 vs +2.059 |
| S1 spacing a = 1/4 within 0.2 D_EH of continuum | FAIL (narrow) | 0.25 |
| S2 spacing deviation falls monotonically | PASS | 1.84, 0.34, 0.25 |
| W1 ripple length 64 within 0.2 D_EH of continuum | FAIL | 1.61 |
| W2 wavelength deviation falls monotonically | FAIL | 1.54, 1.65, 1.62, 1.61 |

Frozen decision text (neither S1 nor W1): "no convergence to the continuum on a regular lattice in this range: the
construction (not the randomness) misses the continuum."

## Numbers (even part (D(+m)+D(-m))/2, regulator sum)
- A (cubic box 8): +0.0002 / +0.122 / +2.194 at s = 1/4, 1/2, 1 (Poisson EX-GC153 +0.0008 / +0.137 / +2.059; continuum
  +0.0029 / +0.071 / +0.352). Uniform squeeze even part (s = 1) -1.166.
- S (physical box 8 x 4^3, continuum +0.0732): a = 1: -0.202; a = 1/2: +0.124; a = 1/4: +0.111.
- W (spacing 1, transverse 8; continuum, D_EH): L 8 +2.194 (+0.352, -1.198); 16 +1.086 (+0.098, -0.599);
  32 +0.489 (+0.004, -0.299); 64 +0.234 (-0.007, -0.150).

## Reading (post hoc, not scored)
1. **Randomness is not the cause.** The regular grid gives the random-point numbers at every mass scale.
2. **At spacing 1 the lattice has a fixed long-wave term with the wrong sign.** even x L is nearly constant
   (17.6, 17.4, 15.7, 15.0), i.e. even / D_EH = -1.83, -1.81, -1.63, -1.56: a k^2 (Einstein-type) term about 1.6 times
   the Einstein size with the opposite sign, slowly shrinking with L. The continuum is a small fraction of D_EH at these
   k (-0.29 ... +0.05). Longer waves at fixed spacing cannot remove it, because it is the induced coefficient itself.
3. **Finer spacing moves the lattice toward the continuum.** At a = 1 (masses 0.3-1.2 per spacing) the even part has the
   wrong sign; at a = 1/2 and 1/4 it has the continuum sign and is 1.7x and 1.5x the target. Convergence from 1/2 to 1/4
   is slow (difference 0.051 -> 0.037, factor 0.73); simple a or a^2 extrapolations give +0.097 / +0.106, not +0.073, so
   two points cannot show the limit is the continuum.
4. So the wrong-sign gravity coefficient seen since EX-GC147 is a coarseness effect of masses near the cutoff (m a not
   small), not randomness. Whether the construction converges to the right coefficient needs a = 1/8 (S8: 64 x 32^3
   lattice; S4 cost 3.9 PC core-h, S8 ~20x that, roughly 60-80 PC core-h), or a cheaper check of the a-dependence at fixed physical box.

Closure: PI only.

**PI CLOSED 2026-12-18 21:29 UTC (Richard: "close what hasn't been closed").**
