# EX-GC214 — Does Delaunay–Voronoi duality protect a single field?

2026-12-27 · Codex · EXPLORATORY · [Plan frozen at 99c8480](../../spec/EX-GC214_plan.md) · [Measurements](results.json) · [Independent checks](recompute.json)

**No for the real edge field tested here.** A Delaunay edge and the Voronoi three-face it crosses give two ways to record one value. The exchange operation of [GC213](../EX-GC213/EX-GC213_note.md) works on a pair of independent arrays. Once both must describe the same field, the operation takes every nonzero allowed pair outside the allowed space. All 24 random samples also rule out a replacement symmetry commuting with the tested single-field stiffness.

For example, the first 12-point network has 51 edges. Removing 11 arbitrary vertex-potential differences leaves 40 independent field coordinates. Recording their dual values still leaves 40. Giving the dual array independent initial values gives 80 and pairs all the stiffness eigenvalues. Those additional coordinates need their own physical justification.

## Prior work and scope

The catalog search covered 395 rows. [GC104](../EX-GC104/EX-GC104_note.md), [GC106](../EX-GC106/EX-GC106_note.md) and [GC133E](../EX-GC133/stageE/EX-GC133E_note.md) tested Hodge-based responses. [GC162](../EX-GC162/README.md) inventoried available geometric data. [GC174W](../EX-GC174/EX-GC174W_note.md) exposed a support and state-count mismatch. [GC204](../EX-GC204/EX-GC204_note.md) and [GC208](../EX-GC208/EX-GC208_note.md) studied gauge counting and complementary cuts. The new question concerns the action of an operator **after** identifying redundant descriptions and removing gradients. We use one real integral per edge, not the eight colocated components of GC213.

## Why the exchange fails

Write a for edge integrals, b for oriented dual three-face integrals, and W for the positive diagonal ratio of dual three-volume to edge length. The single-field relation is b = W a. The sign of the reverse Hodge star on odd forms in four Euclidean dimensions gives the candidate

$$
J(a,b)=(-W^{-1} b, W a),\qquad J^2=-I.
$$

The squared norm is aᵀWa + bᵀW⁻¹b. In normalized coordinates x = W¹ᐟ²a and y = W⁻¹ᐟ²b the map is simply (x,y) → (−y,x). The allowed pairs (x,x) go to (−x,x), perpendicular to **every** allowed pair. Projecting back gives zero. Choosing a different orientation consistently changes coordinates and leaves this result intact. Applying the forward and reverse stars in succession gives a minus sign, but neither star alone is a quarter-turn within the independent coordinates.

Could we identify the arrays differently? For a real graph b = M a let C = W⁻¹M. Invariance requires a new a′ = −Ca with C a′ = a, hence C² = −I. An isometric identification also needs CᵀWC = W. To respect the stiffness, C must preserve each eigenvalue space of the single-field evolution operator after gauge removal. A simple real eigenmode cannot carry such a C. Thus an alternative identification would already have to supply the internal structure we hoped to derive.

## What was measured

Eight independent samples each at 12, 20 and 32 points in a four-dimensional unit cube. Each Voronoi cell was clipped to the walls. Edges and triangles correspond to positive-measure shared faces of two and three cells. Let D₀ map vertex potentials to oriented edge differences and D₁ map edges to triangular circulations. V is dual area divided by triangle area. The stiffness in normalized edge coordinates is

$$
A=W^{-1/2}D_1^T V D_1 W^{-1/2}.
$$

The corresponding dual derivative from dual two-faces to dual three-faces is D₁ᵀ up to orientation sign. Its weighted adjoint is V D₁ W⁻¹. We used reciprocal dual metrics. The resulting normalized matrix equals A by construction. This verifies consistent bookkeeping, not a second physical field. We removed the span of W¹ᐟ²D₀ and used the same normalized subspace on the dual side. The identified embedding (x,x)/√2 preserves the norm and returns the single stiffness. Omitting normalization would double both quadratic energy and norm.

| Frozen check | Outcome |
|---|---|
| Geometry and incidence | 24/24 pass. Total volume error ≤ 2.23 × 10⁻¹⁶. D₁D₀ exactly zero. Ranks N−1 and E−N+1 throughout. |
| Double star and identification | 24/24 pass. Square and norm checks below 1.4 × 10⁻¹⁵. Largest absolute overlap after exchange 4.88 × 10⁻¹⁶. |
| Spectra | 24/24 pass. Relative doubled-pair mismatch ≤ 2.06 × 10⁻¹⁵. Identified spectrum differs from single by ≤ 1.82 × 10⁻¹⁵ relative to spectral radius. |
| Alternative identification | Excluded for the tested operator by a simple eigenvalue in every sample. |

| Points | Independent coordinates after removing gradients | Doubled coordinates |
|---:|---:|---:|
| 12 | 35–43 | 70–86 |
| 20 | 85–102 | 170–204 |
| 32 | 174–205 | 348–410 |

Eleven samples had odd independent dimension, enough by itself to exclude a real square root of −I. In the other thirteen, even dimension allowed an abstract quarter-turn but the spectrum ruled out one preserving the dynamics. Across all 2,531 retained modes the minimum neighboring separation divided by the corresponding spectral radius was 1.25 × 10⁻⁷. The frozen test required just one isolated mode per sample above 10⁻⁷. Even the weakest sample had one separated by more than 9% of its spectral radius.

## Independent checks and limitations

Run [python src/exgc214.py](../../src/exgc214.py) then [python src/exgc214_recompute.py](../../src/exgc214_recompute.py) with NumPy and SciPy. The second calculation replaced half-space clipping with reflected point images on one sample per size. All 1,186 checked weights agreed within 1.13 × 10⁻¹¹ relative error. It assembled the weighted boundary by deleting vertices in turn and used singular values instead of gauge projection and stiffness diagonalization. All 24 spectra agreed within 2.74 × 10⁻¹⁵ of spectral radius.

The identification obstruction holds for any invertible positive W with this dual relation. The spectral evidence is narrower. Finite boundaries, random geometry and the chosen curl energy can split levels. These are stiffness modes, not direct observations of particles, current or gravity. Other representations, signatures and boundary conditions remain possible.

## Implication for phase and time

A coordinate and its conjugate momentum are independent initial data of one oscillator. A coordinate and its Hodge image are redundant descriptions. For a mode of frequency ω > 0 the real phase-space map (q,p) → (−p/ω,ωq) preserves oscillator energy and squares to −I. It changes the phase of one oscillation without requiring a second oscillator. It does not by itself give two stationary states with opposite currents.

For the [fixed-population question](../../discussions/2026-12-26_fixed-population-phase-and-time.md), I would require a proposed dynamical mechanism to exhibit two independently measurable circulating responses after the canonical and gauge constraints are accounted for. Merely observing the sine and cosine components of one mode would repeat the counting error. No such mechanism was tested here.
