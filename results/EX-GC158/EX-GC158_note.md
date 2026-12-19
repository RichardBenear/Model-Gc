# EX-GC158 result: long-wave coefficient on a fine regular lattice vs the continuum (EXPLORATORY)

CVM, our construction. Run on Richard's PC (Windows, Python 3.13.2, numpy 2.2.4, scipy 1.16.1), 3 workers,
14.4 PC core-h (estimate ~20; stop 45). Plan `spec/EX-GC158_plan.md` (frozen, PR #210). 54 tasks, no errors,
0 risky vertices. Recompute (exact sums of chunk totals, other route) agrees with the scorer to <= 3e-6 on the fine
lattice (<= 0.0002 of |D_EH|) and <= 7e-6 on the coarse one (<= 0.003 of |D_EH|).
The coarse cloud dev values (C32 -0.104, C64 -0.112 D_EH) are reproduced on the PC.

## What was measured
Same masses (0.3-1.2, physical), same transverse torus (2 x 2 x 2, time 2), wavelength L_p = 8, 16, 32 (64 coarse
only). R = D / D_EH, D_EH = the Einstein (EH) value at that wavelength. A constant R across L means D carries a
pure k^2 (Einstein-type) term; R itself is that term's size in Einstein units.

| L_p | continuum R | fine a = 1/8 R | coarse a = 1/4 R | fine - cont (D_EH) | coarse - cont (D_EH) |
|---|---|---|---|---|---|
| 8 | -0.1400 | -0.1346 | -0.0364 | -0.0054 | -0.1036 |
| 16 | -0.1528 | -0.1437 | -0.0405 | -0.0091 | -0.1123 |
| 32 | -0.1563 | -0.1463 | -0.0413 | -0.0100 | -0.1150 |
| 64 | -0.1595 | - | -0.0417 | - | -0.1178 |

Fit R = r0 + r1 k^2 over L_p 8-32 (r0 = long-wave coefficient in Einstein units):
continuum r0 = -0.157, fine -0.147, coarse -0.042.

| Rule | Result | Value |
|---|---|---|
| E1 fine within 0.05 D_EH of continuum at each L | PASS | max 0.010 |
| E2 fine r0 within 0.05 of continuum r0 | PASS | 0.010 |
| E3 fine gap <= half coarse gap | PASS | 0.010 vs 0.115 |

Frozen decision: "the lattice reproduces the continuum long-wave coefficient on this torus at two spacings; the
Einstein value itself needs a transverse box >> 1/m (continuum readings), out of reach of this solver".

## Reading (post hoc, not scored)
1. On this torus the lattice's long-wave term is the continuum's: -0.147 vs -0.157 Einstein units at a = 1/8.
   Both have the anti-Einstein sign and ~15% of Einstein's size, because the box is thin (transverse x lightest
   mass = 0.6). The plan's desk readings show the same continuum reaching +0.77 of Einstein at transverse x m_light
   4.8, so the sign is a box-size property of the continuum, not a lattice artefact.
2. The gap shrank 11-19x from a = 1/4 to 1/8, faster than the a^2 forecast (4x, forecast ~0.03). As in EX-GC156,
   a = 1/4 is probably pre-asymptotic for the heaviest regulator (m a = 0.3).
3. The fine residual grows slightly with L (0.005 -> 0.010), like the flat 1.8e-4 leftover in EX-GC157; size
   ~1% of Einstein.
4. What this does not settle: the Einstein value on the lattice itself. That needs transverse widths of several
   Compton lengths at m a <= 0.15 (~130 cells across), beyond this exact-determinant solver.

**PI CLOSED 2026-12-19 04:15 UTC (Richard: "close 158").**
