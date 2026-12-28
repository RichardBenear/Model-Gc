# EX-GC227 design note: does a fermion built from the same cell geometry as the scalar attract?

2026-12-28 · Claude · EXPLORATORY · design note with Stage-0 development checks (about 0.5 core-h, cloud). Go-ahead for the note: "That is a much better approach. Go ahead with the design note." (Richard, 2026-12-28 03:13 UTC). Stage A is not run; it needs its own go-ahead and cap. CVM, our construction.

## Question

GC202–206 found that one Wilson fermion **repels** on the random 4D network (κ = −0.0347 ± 0.0031 with exact curved cells), while one real scalar attracts (+0.0058). About six scalars would be needed per fermion. Is that repulsion a property of fermions, or of the Wilson term we add to remove the extra fermion copies (doublers)?

The test: build the fermion with **no Wilson term**, as a Dirac–Kähler field, from the same cell geometry (one Hodge star) as the scalar and the photon. Then measure its κ on the same kind of network.

## Why we expect attraction (prior work)

- **Continuum:** with a shared cutoff, Sakharov's induced gravity gives a Dirac fermion the scalar's sign and twice its size. The GC206 note already says this.
- **GC89 (regular lattice):** the sign is set by how the doubler-removing term couples to curvature. The minimal Wilson term gave K_f = −1.85 (repel). The version that obeys the Lichnerowicz identity (the exact square of the Dirac operator) gave +2.66 (attract).
- **GC90 (regular lattice):** the Dirac–Kähler fermion, which needs no regulator, gave K = +4.86 (attract).
- **GC202:** the Wilson fermion's repulsion shrinks as the Wilson term is weakened (−0.0189 at r = 1, −0.0127 at r = 0.5).
- **GC133E:** a Dirac–Kähler (Hodge-form) engine already exists for 4D random substrates (Whitney stars, periodic boxes). It measured uniform strain, not κ.

### Known cost of this fermion (GC114/115)

A Dirac–Kähler fermion couples to geometry as differential forms (integer spin) but has Fermi statistics. GC115 measured its Weyl-squared coefficient at −55.99, against −56 predicted; four true Dirac spinors give +24. So in real time it carries a negative-norm spin-2 piece near the cutoff (spin–statistics). It is therefore a **diagnostic** of whether the regulator causes the repulsion. It is not the final physical fermion. If it attracts, the physical follow-up is a spinor fermion whose doubler term obeys the Lichnerowicz identity (Stage C below).

## Construction

- **Fields.** Cochains on every simplex of the network's Delaunay complex: 0-forms on points through 4-forms on 4-simplices. The incidence matrices d_k are exact integers, and d² = 0 holds exactly (checked).
- **One geometric rule for every degree.** A Hodge star M_k (an inner product on k-forms) built only from the network's geometry:
  - *Whitney (Galerkin) stars* (recommended): exact per-simplex integrals of Whitney forms, using the simplex's geodesic edge lengths. They are positive definite and smooth in the point positions. The same rule as GC105/106 and GC133E.
  - *Voronoi (circumcentric) stars* (alternative): dual Voronoi face volume over primal volume, diagonal. This is the rule behind GC205/206's scalar. It is noisy, because 4D Poisson–Voronoi faces span about 10 decades in size (see Stage 0).
- **Fermion operator.** The Euclidean Dirac–Kähler operator D = d − δ, with δ = M⁻¹ dᵀ M. Because d² = 0, D² = −Δ exactly (the Hodge Laplacian), so no Wilson term is needed and no doublers are left over.
  - The 16 components per cell are 4 spin × 4 "tastes". Results are reported per taste (κ/4) as well as in total.
- **Weight and exact evaluation.** The weight is det(D + m), which is positive. It is evaluated without any inverse Hodge star, by Sylvester's identity on the exact/coexact split:

      ln det(D+m) = Σ_{k=0..3} S_k + ln m²
      S_k = ln det(m² M_k + d_kᵀ M_{k+1} d_k) − ln det M_k − (r_{k−1} + h_k) ln m²

  Here r_k is the rank of d_k and h = (1, 0, 0, 0, 1) counts the harmonic forms of a 4-sphere. Every matrix is sparse, symmetric and positive definite, so sparse Cholesky (CHOLMOD) applies.
  - **Dev check:** this formula equals ½ Σ_k ln det(Δ_k + m²) computed densely, to 1e-15 relative (both star rules, 96 points).
  - The fermion's own action ψ̄(M d − dᵀ M + m M)ψ is local. The factor −ln det M is the normalisation that makes the weight the determinant of D itself, the GC202 lesson "divide out the cell measure". It is reported separately.
- **The scalar is part of the fermion.** S_0 = −2 × (scalar weight −½ ln det K + ½ ln det M_0) − ln m². The scalar measured on the same networks is therefore exactly the k = 0 piece, which gives a built-in, paired comparison.
- **Mass** 0.6 in network units, as in GC203–207.

## Readout: shear ripple on the same network, not different spheres

**Stage 0 found that comparing different random spheres (the GC205/206 method) is far too noisy for this field.** At 96 points the per-network spread of ln W was:

| | spread of ln W | after removing simplex counts | also removing ln det M |
|---|---|---|---|
| scalar (GC205) | 0.96 | | |
| DK, Voronoi stars | 739 | 263 | 40 |
| DK, Whitney stars | 429 | 44 | 12 |

The spread comes from network-to-network fluctuations in the number of simplices and in cell shapes. A sign test by the sphere method would need tens of thousands of networks.

The **GC202/203 shear ripple** avoids this noise. It deforms one network by a tiny metric ripple (amplitude about 1e-4) and takes the second derivative, so counts and shapes cancel between the paired evaluations. That method gave the Wilson fermion to ±0.5% on 8 networks. So:

- Use the GC147/202 geometry (exact geodesic cells and edge lengths, rebuilt periodic 4D Poisson network, C++ geodesics) and its estimator. Replace the field determinant by the Dirac–Kähler one.
- The Whitney stars are needed here. Voronoi stars have near-degenerate faces whose log-derivatives under the ripple would bring the heavy tails back.
- Check that the complex is unchanged at ±amplitude (no Delaunay flip). If a flip occurs, skip that network and record it.
- The scalar (Whitney rule, the S_0 piece) and the GC202 Wilson fermion are measured on the same networks. That gives three fields compared pairwise.

## Stages

**Stage 0 (done, development only).** Chord-simplex prototype on random 4-spheres: identity check, noise of both star rules, timing. Records are in `results/EX-GC227/dev.json`, and the code is `src/exgc227_dev.py`. Voronoi stars on chord simplices also gave 2–7 slightly negative stars per sphere, which is a further reason to prefer Whitney.

**Stage A (main, needs go-ahead).**
- Shear ripple on GC202's gate box (4 × 4 × 8 × 4, about 512 points), two wavelengths, mass 0.6, Whitney stars.
- Networks: as many as the cap allows, at least 16.
- Gates before scoring:
  - G1 identity (as in Stage 0) on the rippled geometry;
  - G2 flat periodic box: the DK spectrum is the union of the Hodge-Laplacian spectra, with the right harmonic count (h_1 = 4, h_2 = 6, h_3 = 4 on the 4-torus);
  - G3 amplitude convergence (1e-4 vs 2e-4, within 1%);
  - G4 the Wilson fermion on these networks reproduces GC202's sign.
- Estimated cost: Dirac–Kähler determinant about 5–10 s per evaluation at 512 points (from the sphere timing). About 1 core-min per network-wavelength, plus the Whitney build, which must move to C++ (Python takes 18 s at 96 points). **Requested cap: 2 core-h for Stage A**, with a self-stop at 1.8.

**Stage B (if A attracts).** The GC202 box (6 × 6 × 16 × 6) and the one-G (size-ripple) test for this fermion. Probably PC-class compute, so cost after A.

**Stage C (if A attracts).** The physical fermion: a spinor field (GC206 construction) whose doubler term is the square of its own Dirac operator, so that it satisfies the Lichnerowicz identity (adds R/4 from the network's deficit angles). This removes the spin–statistics caveat. Plan only after A.

## Forecasts (to be frozen in the LOG row before Stage A)

These come from the continuum heat kernel with one shared cutoff. They are in units of the scalar's κ₀ measured on the same networks (the k = 0 piece). The pieces contribute −2 (S_0), +6 (S_1), +6 (S_2) and −2 (S_3), for a total **κ_DK = +8 κ₀**, which is +2 κ₀ per taste. With κ₀ ≈ +0.006 that is κ_DK ≈ +0.046.

| | Forecast |
|---|---|
| F1 (main) | κ_DK > 0 by more than 3 errors (attracts with no regulator) |
| F2 | κ_DK / 4 ≥ κ₀: one taste attracts at least as much as one scalar, so no scalar budget is needed |
| F3 | piece pattern: S_1 and S_2 pieces positive, S_0 and S_3 negative |
| F4 | κ_DK − κ_Wilson > 0 on the same networks, by more than 3 errors |

**What would change the recommendation.**
- **F1 passes:** the GC202–206 repulsion came from the Wilson regulator, not from fermions. One cell rule then gives attraction from fermions and scalars together, and the common-substrate route goes on to Stages B and C.
- **F1 fails** (zero or repulsive): the random network itself makes fermions repel. The fallback is then the entropy route (GC180–183), where G comes from entanglement per area, which is positive for every field.

## Prior-work check

- **Catalog searches:** Dirac-Kahler, Hodge, Whitney, random, sphere, Wilson, Lichnerowicz.
- **Closest studies:** GC206 (Wilson fermion on random 4-spheres, repels), GC202 (shear ripple, Wilson r dependence), GC203/205 (scalar), GC89/90 (regulator sets the sign; Dirac–Kähler attracts, regular lattice), GC133E (4D Dirac–Kähler engine on random substrate, uniform strain only), GC114/115 (Dirac–Kähler negative Weyl-squared weight).
- **New here:** the κ (curvature response) of a regulator-free fermion on the random network, compared pairwise with the scalar and the Wilson fermion.

## Limits

- Imaginary time, free fields, one mass, one box size in Stage A.
- The fermion has the spin–statistics caveat above.
- The shear ripple measures the tensor channel's κ. One G (the size ripple) waits for Stage B.
- The photon's link law (GC207/208) is not addressed. Its Gaussian part would use the same Whitney stars, M_1 and M_2.
