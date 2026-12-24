# EX-GC183: does the entanglement-to-gravity factor survive a substrate with no mesh memory, and a second mass? (EXPLORATORY, desk)

**PI CLOSED 2026-12-24 19:20 UTC ("close 183").**

Date 2026-12-24. Go-ahead: "close gc182 and go ahead with the mesh rebuild test" (Richard, 17:59 UTC). The LOG row
with frozen forecasts and the engine were committed before the run (f66daef0). Amendment 1 was committed before its
rerun (c2c2ace2). CVM project, our construction.
- Code: `src/exgc183.py`, `src/exgc183_score.py`, `src/exgc183_amend_score.py`, `src/exgc183_recompute.py`.
- Records: `EX-GC183_<part>.json`, both score files, `EX-GC183_recompute.json`.
- Cost: 1.33 core-h for the frozen run plus 0.57 for the amendment (1.90 recorded), and about 0.1 unmetered for the
  recompute and development. That is close to the 2 core-h exploratory default.

## Conclusion first

- **On the finite-element substrate the factor is mass-independent.** At m 1.0 we get η·4G = **1.93**, against 1.94
  at m 0.5 (0.4 % apart). The polarisations agree to 9 % ± 4 %.
- **Removing the mesh memory removes the uniform (graviton-mass) term, but it does not keep the factor.** The
  mesh-free substrate has the same random points, but couplings set only by current metric distances. That is the
  limit of rebuilding the network at every geometry. Its uniform term is 2–5e-4 per volume, against 0.55 for the fixed
  mesh: more than a thousand times smaller. But η·4G becomes **4.6** at m 0.5 and **7.2** at m 1.0. That is far from
  1.94, it depends on mass, and the stiffness itself is small and varies by about a factor of 2 between samples.
- **Reading.** Entanglement and induced G share the same cutoff-scale origin, but their ratio is set by the
  microscopic coupling rule. It is not a universal property of random substrates. Jacobson's identity (ratio 1) holds
  on none of the three discretisations tried: FEM 1.94, mesh-free 4.6–7.2, cubic grid 0.34–0.44 and anisotropic.
  Turned around, η·4G = 1 could be used as a **selection rule** for the substrate's coupling. The FEM rule already gives
  a fixed, mass-independent number, so a nearby rule might give exactly 1. That is a suggestion, not a result.

## Frozen forecasts (scored as registered, `EX-GC183_score.json`)

| forecast | result | verdict |
|---|---|---|
| H0: B > 0 in every part | mesh-free (5σ cutoff) has negative samples | FAIL (numerical defect, see Amendment 1) |
| H1: mesh-free uniform term < 0.05 per volume | 0.0073 (m 0.5), 0.0057 (m 1.0) | PASS |
| H2: mesh-free cross/plus − 1 within 3 SE | +190 % ± 470 % | PASS (only because of the noise) |
| H3: mesh-free η·4G at m 0.5 within 15 % of 1.94 | 0.010 | FAIL (stiffness invalid) |
| H4: mass universality, FEM / mesh-free | FEM 1.93 vs 1.94 (−0.4 %); mesh-free −57 % | FEM PASS; mesh-free FAIL |

## Amendment 1 (post hoc, disclosed; the frozen scores above are kept)

The mesh-free stiffness changed sign between ε 0.01 and 0.005. The cause is the hard cutoff at 5σ in metric distance:
as ε changes, pairs near the cutoff enter or leave the sum, which is a discontinuous jump. The entropy (no ε) was not
affected. The amendment reran the mesh-free stiffness with **no cutoff** (dense couplings; every distance stays below
half the box) for both masses, 3 samples each. It also checked the no-cutoff entropy at R 8 and 10, which is 0.993–0.997
of the 5σ value, so η was scaled by that ratio. With no cutoff, ε 0.01 and 0.005 agree to about 4 % (sample 0), so the
stiffness is now resolved.

| mesh-free, no cutoff | B (3 samples) | cross/plus − 1 | uniform per V | η | η·4G |
|---|---|---|---|---|---|
| m 0.5 | 7.4e-6 (4.2–9.6e-6) | −18 % ± 9 % | 4.5e-4 | 0.00171 | **4.56** |
| m 1.0 | 1.6e-6 (0.1–2.7e-6) | −41 % ± 26 % | 2.3e-4 | 0.00058 | **7.24** |
| FEM (frozen run, m 1.0) | 2.39e-4 | +9 % ± 4 % | 0.55 | 0.0232 | **1.93** |

## Checks

- **Separate recompute** of the 5σ mesh-free route. It used a periodic k-d-tree neighbour list with an explicit pair
  loop and a generalised eigensolver. E0, the uniform term, P1 and P2 agree to ≤ 1.3e-9; the entropy at R 8 agrees to
  ≤ 9e-11 (symplectic route). The no-cutoff amendment uses the same code with the cutoff removed; it was not recomputed
  separately.
- The mesh-free Laplacian matches the continuum: interior Kf/(Mf) is 0.150, against 0.148 for the Gaussian kernel at
  k 0.4. A first try with a 3.5σ cutoff gave 0.112 and was fixed before the LOG row.

## Limits

- **The mesh-free substrate is a stand-in for a rebuilt Delaunay mesh, not the same thing.** An exact
  Delaunay-in-metric rebuild needs a 3D flip engine we don't have. The Gaussian kernel (σ 1) is a soft, nonlocal
  coupling, which explains its much lower entanglement (about 20 × smaller) and much smaller stiffness.
- The mesh-free stiffness varies by about 2 × between samples. Three samples per mass is thin; the m 1.0 cross/plus
  agreement is poor.
- One scalar, one box (L 16), two wavenumbers. Static stiffness only.

## What to do with it

If the programme follows the entropy route, the next question is design, not measurement: which local coupling rule on
a random substrate gives η·4G = 1, and does it keep that value as the mass changes, as FEM's 1.94 does? FEM-type rules
with a tunable local term would be the first family to try. Otherwise this line can stop here, recorded as: positive
and isotropic on random substrates, but the identity is rule-dependent.
