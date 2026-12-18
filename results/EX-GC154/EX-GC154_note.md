# EX-GC154: continuum forecast at the actual box-8 wavelengths — desk result (EXPLORATORY, cloud)

CVM, our construction. PI 2026-12-17 23:05 UTC: "go ahead and do the desk calculation." No PC run. Cloud ~1.5 core-h.
Claude: all roles.

## Result
**At box 8 the continuum itself gives a positive (non-Einstein-sign) response for the masses we use. The Einstein
estimate D_EH = -1.198 s^2 applies only when the fields are much heavier than the ripple wavenumber, and box 8 is far
from that. So the sign of the lattice even part in EX-GC153 agrees with the continuum; its size does not.**

| mass scale s | continuum D | long-wave Einstein D_EH | lattice even part (EX-GC153, P) | lattice / continuum |
|---|---|---|---|---|
| 1/4 | +0.0029 | -0.075 | +0.0008 +- 0.0001 | 0.27 |
| 1/2 | +0.071 | -0.300 | +0.137 +- 0.005 | 1.9 |
| 1 | +0.352 | -1.198 | +2.06 +- 0.10 | 5.8 |
| 2 | -1.475 | -4.79 | (not measured) | |
| 4 | -14.74 | -19.17 | | |

- Method: `src/exgc154_cont.py`, the exgc137c spectral code (exact curved Dirac operator on the antiperiodic 4-torus,
  plane waves in x0, x1, x3, pseudo-spectral in x2), same tt1 channel, D = 2[Pi(n=2) - Pi(n=1)], per mass, then the
  usual regulator weights. Its cutoff is not covariant, but the regulator sums converge: s = 1 gives 0.3528/0.3520/
  0.3538/0.3523 for cutoffs 4/6/8/8 (grid 4-8 points per unit). Small-s values need step 0.04 (step 0.01 loses ~0.01
  to round-off in the regulator cancellation).
- Einstein check: continuum/EH = -0.29, +0.31, +0.77 at s = 1, 2, 4, moving toward 1 as the fields get heavier than
  the wavenumber (k2/m_lightest = 5.2, 2.6, 1.3). The continuum sign flips between s = 1 and 2.
- The lattice even part has the continuum sign at s = 1/4, 1/2, 1 but not its size: 0.27x, 1.9x, 5.8x. Box 8 puts
  the ripples at 4-8 point spacings (k a = 0.79, 1.57), so lattice corrections in k a and in m a are both large.

## Reading
- The earlier comparisons with D_EH = -1.198 (EX-GC147-153) used a long-wave estimate outside its range; the
  continuum answer at those wavelengths is +0.35 at s = 1. EX-GC153's even part is not "anti-Einstein" in a meaningful
  sense: it has the sign the continuum has there.
- A clean Einstein test needs ripple wavelength >> field Compton length >> point spacing. With m ~ 0.3 that means
  boxes of ~30+ spacings, beyond the 4D random substrate's reach on the PC (box 12 is ~2 PC h and 8 GB per sample).
- What box 8 can test is whether the lattice approaches the continuum (lattice/continuum -> 1) as k a and m a fall.
  A regular-grid version of the same construction would show how much of the 0.27-5.8x mismatch is ordinary lattice
  coarseness rather than randomness, and could reach much bigger boxes.

**PI CLOSED 2026-12-18 21:29 UTC (Richard: "close what hasn't been closed").**
