# EX-GC178 — Is the +-m regulator pairing a twisted-mass fermion doublet?

2026-12-24 · EXPLORATORY desk check · Claude · CVM, our construction · PI closure pending.
[Plan](../../spec/EX-GC178_plan.md) (committed 20672443 before any computation). Code `src/exgc178.py` →
[flat.json](flat.json), [gate.json](gate.json), [curved_m0.3_0.6.json](curved_m0.3_0.6.json); recompute
`src/exgc178_recompute.py` → [recompute.json](recompute.json). Cost about 0.1 cloud core-h.

## Conclusion
**Yes, up to a small lattice term.** Averaging each Wilson spinor over +m and -m (GC153's fix) behaves like a
two-flavour **twisted-mass doublet**, the standard lattice-QCD construction: one fermion pair whose masses are
rotated opposite ways by gamma5. Both remove the odd-in-mass Wilson term exactly in any geometry. On the curved
construction-B box their ripple responses agree to **1.1% at m = 0.3 and 4.6% at m = 0.6**. The difference grows as
m^2, as the desk algebra says (it comes from a 4 W^2 m^2 lattice term).

So the pairing can be read as each fermion coming with a flavour partner (like an up/down pair), not as an ad hoc
average. The twisted form has two bonuses: its determinant is positive (the square of one operator,
det(D^dag D + m^2)), and in lattice QCD it is the form whose leading Wilson artefacts cancel by symmetry. It does
**not** remove the Pauli-Villars regulator fields, and it does not change the sign of the response (the dev box is
thin, so that sign is not the physical one; GC173).

## Results
**Flat 4D lattice (L = 16), uniform shear coefficient per site:**
| m | paired | twisted | difference |
|---:|---:|---:|---:|
| 0.1 | 2.0267 | 2.0245 | 0.11% |
| 0.3 | 2.0359 | 2.0164 | 0.96% |
| 0.6 | 2.0680 | 1.9895 | 3.80% |

**Curved (GC174X dev box: construction B, L = 8, transverse 4, eps 0.01):**
| m | paired ripple D | twisted ripple D | difference | paired uniform | twisted uniform |
|---:|---:|---:|---:|---:|---:|
| 0.3 | 214.31 | 216.70 | 1.1% | 2821.5 | 2782.2 |
| 0.6 | 197.24 | 206.37 | 4.6% | 2898.7 | 2740.2 |

The paired values reproduce the GC174X development numbers (+214 / +197 even part).

## Forecasts (frozen in the plan)
- T0 gamma5-hermiticity on the construction-B operator (flat and ripple): **pass** (<= 6e-17).
- T1 twisted response at -m equals +m: **pass** (exactly equal).
- T2 flat difference grows as m^2 (ratio 0.6/0.3 in 2.5-6) and is below 10% at m = 0.1: **pass** (ratio 3.95; 0.11%).
- T3 curved: same sign at both masses, difference below 40% at m = 0.3: **pass** (1.1%).

## Recomputation
The twisted doublet built explicitly as D + i mu gamma5 and D - i mu gamma5 (two LU factorisations, no D^dag D)
equals (1/2) ln det(D^dag D + mu^2) to 2e-16 on a flat and a ripple block at mu = 0.3 and 0.6.

## Limits
One small thin box (L = 8, transverse 4), two masses, regular construction-B points; the random-substrate version is
not run. "Maximal twist" uses the free critical mass (zero); on an interacting or strongly curved lattice the critical
mass shifts. No physical partner flavour is identified; this is a reading of the regulator rule.
