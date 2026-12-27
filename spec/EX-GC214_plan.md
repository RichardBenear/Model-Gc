# EX-GC214 — Is the Delaunay/Voronoi pair a single-field symmetry?

2026-12-27 · Codex · EXPLORATORY · Richard requested investigation and publication. Frozen before calculation.

Prior search of 395 catalog rows and notes for Hodge, cochain, dual area/volume, primal, double counting and duality. GC104–106 and GC133E tested Hodge responses, GC162 existing geometry, GC174W support and contact, GC204–208 gauge counting, GC213 duplicated equivalent vector transports. No equivalent test located of a real symmetry on the identified edge/dual three-cell data. This is a finite kinematic and spectral diagnostic, not a vacuum production run.

## Construction

Uniform random points in the 4D unit cube, default_rng(214000+100*N+s), N=12,20,32, s=0..7. Intersect Voronoi cells with cube walls. Retain nerve edges and triangles with positive dual measure. Delaunay edge carries a real integral a. Its dual three-face carries b = W a with positive W = dual volume / edge length. Let D0,D1 be vertex-edge and edge-triangle coboundaries. Use curl energy D1ᵀ W2 D1 with W2 dual area / triangle area and metric W. Remove exact gradients. This is a finite clipped complex with no claim about infinite-volume boundaries. Compare the reciprocal dual formulation. In the dual, exchange d with its adjoint under the complementary cell correspondence. No independent, fitted onsite masses.

## Frozen predictions and checks

1. All 24 samples: volumes sum to one within 1e−9, D1 D0 = 0, rank(D0)=N−1, rank(D1)=E−N+1 at absolute 1e−8. Check one seed per size independently by reflected point images or direct bisector intersections.
2. Analytic prior: the star on the doubled space maps (a,b) to (−W⁻¹b,Wa). Square −I and weighted norm preserved. Expect forward/inverse normalized basis errors <1e−10. After identification the allowed graph has E independent coordinates before gauge and E−N+1 after gauge. Predict its image is orthogonal to it in the combined metric (overlap <1e−10), so this star fails to act within one field.
3. Canonical primal and dual kinetic matrices agree to relative 1e−9 after normalizing by their own metrics. On the transverse sector compare independent doubled data (exact pairing), identified data (single spectrum). Predict at least one isolated eigenvalue per single sample, relative separation >1e−7 of the spectral radius. One simple eigenvalue excludes any real orthogonal commuting square root of −I. Check using an independent singular-value spectrum. Record parity, gaps and any failures. A positive result for duplicated data is an algebraic control.
4. Analytic alternative: can choosing an arbitrary real linear graph b = M a repair invariance? Derive the condition on W⁻¹M and check whether metric compatibility and kinetic invariance allow it. Discuss independent conjugate momentum versus duplicated coordinates. No circulation claim.

Use local Python NumPy/SciPy. Keep failed forecasts. No tuning of graphs for a preferred sign or spectrum.
