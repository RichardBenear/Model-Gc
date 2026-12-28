# EX-GC228 (EXPLORATORY): the curvature-corrected Wilson fermion is consistent with one G (size/shear 1.05 ± 0.14, unresolved by the frozen rule); network deficit angles are unusable on this network

Model Gc / CVM work is our own construction. 2026-12-28 | Claude | Go-ahead: "try the ripple test and the deficit-angle test" (Richard, 13:37 UTC) | about 1.9 core-h of the default 2.
Closure: PI CLOSED on merge of the record PR, unless the PI says "it's open".

## Conclusion

1. **One G: consistent, but not settled by the frozen rule.** The EX-GC227 corrected fermion gives the same κ from the size ripple as from the shear ripple: size/shear = 1.05 ± 0.14 over 12 networks. The frozen EX-GC203 rule needs a 95% half-width at most 0.25; it came out 0.30, so the verdict is **UNRESOLVED**. My frozen forecast E3 (PASS) is therefore not met. It did not fail: 1 is well inside the interval, and 2, the value the plain fermion and scalar hovered near in GC203, is excluded. Post hoc, the two best-measured size wavelengths give 0.111(9) and 0.104(5) against shear 0.108(1).
2. **Deficit-angle curvature: stopped at its gate.** On the fixed Poisson–Delaunay complex the Regge deficits are controlled by slivers: simplex quality goes down to 1e-3 of a regular simplex, one simplex inverts at amplitude 3e-4 in the size ripple, and the per-point first-order deficit noise is 1.8–260 where the smooth value is 0. The resulting κ values are in the thousands (kept unscored in the records). This is the same construction obstruction that stopped the Whitney Dirac–Kähler route in EX-GC227 Stage A, not physics.
3. **Controls reproduce earlier work.** Plain Wilson shear −0.0196(6) (GC202 −0.0189), scalar +0.0057(1) (GC203 +0.0058). Their size ripples are too noisy on this smaller box to say anything (ratios 0.75 ± 0.65 and 0.66 ± 0.66).

## Numbers (box 4 × 4 × 16 × 4, mass 0.6, Wilson r = 1, amplitude 3e-4, 12 networks, no incomplete stars)

| field | shear n = 1, 2 | shear, long wave | size n = 1, 2, 3 | size, long wave | ratio |
|---|---|---|---|---|---|
| corrected fermion (metric R) | .1082(8), .1084(8) | **.1081(8)** | .089(38), .111(9), .104(5) | **.114(15)** | **1.05(14)**, half 0.30, UNRESOLVED |
| plain Wilson | −.0195(6), −.0193(6) | −.0196(6) | −.041(37), −.016(8), −.020(5) | −.015(13) | 0.75(65) |
| real scalar | .0057(1), .0056(1) | .0057(1) | .012(12), .0043(22), .0060(12) | .0038(38) | 0.66(66) |

Forecasts as frozen: E1 (corrected shear in [0.07, 0.15]) PASS; E2 (corrected size > 0 beyond 2 SE) PASS; E3 (one-G PASS) NOT MET, verdict UNRESOLVED.

## Checks
- Perturbative second derivatives (one dense inverse per network) equal the dense slogdet finite differences on the gate network to 1e-4 relative, for plain, metric-corrected and Regge-corrected operators (results/EX-GC228/gate.json, G3); amplitude 3e-4 vs 6e-4 agrees to 1e-3 for the metric version (G4).
- Separate path: a fresh script recomputing shear n = 1 and size n = 3 from the raw records reproduces the scorer (0.10818, 0.10365).
- Flat Regge deficits vanish to 6e-12 on every network.

## What it means for the goal
With the identity-respecting doubler term, one fermion now attracts **and** its weight looks covariant (one G) within 14%. That removes the "6 scalars per fermion" problem without adding fields. What is still not achieved: (a) the size of G is set by the regulator (doublers, r), so it is not a prediction; (b) the curvature term is put in from the imposed metric. The network cannot yet supply it, because its own simplicial curvature is sliver-dominated.

## Next (not run, not approved)
- **Network-intrinsic curvature without simplices:** define the term as the lattice Weitzenböck remainder, the diagonal of (lattice Dirac)² minus the Wilson Laplacian, built from the same Voronoi stars and spin transports. It needs no Delaunay simplices, so no slivers, and it answers Codex's GC89 point ("specify the discrete operator to square"). Cheap desk check first: does it reproduce R/4 on the ripple?
- Settling one G to ±0.25 needs about 18 networks of this box (about 1 more core-h), or the GC203 box on the PI's PC.

## Disclosed choices and limits
Imposed-metric R (computed as e·R1 + e²·R2 from ±1e-2, which avoids finite-difference noise); a_i = Σ star·l² / Σ star·l; fixed Delaunay combinatorics for the Regge attempt; a smaller transverse box than GC203 (4 vs 6), which makes the size ripple noisier.

Files: src/exgc228.py, src/exgc228_score.py, results/EX-GC228/gate.json, records/, EX-GC228_score.json. Platform: Linux cloud, Python 3.13.18, numpy 2.5.3, scipy 1.18.1.
