# EX-GC185: can Kleinert and Zaanen's "world nematic" explain why CVM's vacuum should resist curvature but not shear? (desk note, EXPLORATORY)

**PI CLOSED 2026-12-24 22:43 UTC ("Go ahead and close 184 and 185").**

Date 2026-12-24. Go-ahead: "go ahead and do the desk check" (Richard, 22:08 UTC). Codex ran the literature search
that Richard relayed; Claude commented, and this note is the desk check Claude proposed. Desk only: no run except a
seconds-long algebra check (`src/exgc185_helicity.py` gives `results/EX-GC185/EX-GC185_helicity.json`). CVM project,
our construction.

## Conclusion first

1. **On the wave (tensor) modes, their mechanism gives exactly the Einstein term. On the scalar mode it has the
   wrong sign.** Kleinert and Zaanen's long-distance energy, (1/2ε_c) G_ij (1/−∂²) G_ij, equals the Einstein–Hilbert
   form for both wave polarisations, up to normalisation. For the one remaining physical mode it is positive where
   Einstein is negative. That mode is the transverse-trace scalar, which carries the Newtonian and conformal part.
   Fixing that with a trace term needs coefficient b = −a, an energy that is not positive. No stable elastic medium
   can have it. **So their mechanism removes the graviton mass but does not touch the sign obstruction of GC180.**
   That obstruction says positive-energy constituents give a positive-definite stiffness, while Einstein's is not.
2. **In CVM language, the world nematic is a substrate whose connections follow the current metric.** Dislocations
   (translation defects) are free: connections rearrange, so there is no shape memory. Disclinations (rotation
   defects) are bound: the deficit angles, which are curvature in Regge's sense, are fixed by the metric. A
   Delaunay-in-metric rebuild of a random substrate has exactly this structure. GC137 and GC177 already showed that
   this rebuild removes the uniform term. Kleinert and Zaanen add a prediction we have never tested: **the curvature
   stiffness should survive the rebuild, at about its fixed-mesh value.**
3. **Two corrections to my earlier comment.**
   - Melting the counted cubic lattice would not by itself remove its anisotropy. The nematic keeps the orientational
     order of its parent, so a cubic parent stays cubic.
   - The mesh-free kernel of GC183 is not the "liquid" of their picture. It is a different coupling with its own
     cutoff (Codex's point), so its small stiffness does not test the prediction.
4. **Can the counted vacuum favour the nematic phase by itself?** There is a driving force: on a strained fixed mesh
   the vacuum energy is higher than on the rebuilt one (GC177: +0.585 per vertex against 0). But energy alone does not
   make a phase. A quantum superposition over connectivities (flips) would be needed, and CVM has no flip amplitude
   yet. That is a new ingredient, not a derivation.

## 1. What the paper says (checked)

[Kleinert and Zaanen, "World nematic crystal model of gravity explaining the absence of torsion", arXiv
cond-mat/0309379](https://arxiv.org/abs/cond-mat/0309379):
- They start from an isotropic elastic medium in 3 Euclidean dimensions. h_ij is the stress gauge field, and
  G_ij is its double curl.
- Integrating out proliferated dislocations gives their Eq. (19):
  E′ = ∫ [ (1/4μ)(G_ij² − ν/(1+ν) G_ii²) + (1/2ε_c) G_ij (1/−∂²) G_ij ].
- At long distances, Eq. (20) keeps only the nonlocal term. With ε_c = 8πG and the coupling h_ij T^ij, they get a
  Newton-like law. The sources are disclination (curvature) lines.
- There is no Lorentzian treatment and no lapse. The 4D case is said to be "straightforward" but is not done.
- The curvature coefficient ε_c is the defect-condensate stiffness, not something derived.
- The crystal-gravity formula m_G² = 16πGμ (Zaanen, Balm and Beekman, [arXiv 2109.11325](https://arxiv.org/abs/2109.11325),
  SciPost Phys. 13, 039) is as Codex quoted it. I did not find it in the abstract and have not checked the body.

## 2. Helicity check (`EX-GC185_helicity.json`)

Per k² |h|², with G_ij the linearised 3D Einstein tensor and EH the static Fierz–Pauli form:

| mode | EH | h·G | G(1/k²)G | (tr G)²/k² |
|---|---|---|---|---|
| tensor, cross and plus | +1 | +1/2 | +1/4 | 0 |
| transverse-trace scalar | −1 | −1/2 | **+1/4** | +1/2 |
| longitudinal, vector (gauge) | 0 | 0 | 0 | 0 |

- G_ij(1/−∂²)G_ij is gauge-invariant and has the Einstein k² form on the tensor modes. Codex's k⁴/k² = k² argument
  is right for waves.
- It is positive definite. Einstein's is not: its scalar has the opposite sign, which is the Euclidean
  conformal-factor sign.
- The combination a [G·G − (tr G)²](1/−∂²) does reproduce EH, but it is negative on the scalar. In Eq. (19) language
  this needs ν/(1+ν) = 1, which no elastic medium has (stability needs −1 < ν < 1/2).
- This is the same structure as GC174Y (wrong conformal-to-tensor ratio) and GC180 (sign obstruction). In GR the
  scalar's sign is handled by the lapse acting as a constraint (GC180 R0b), and their model has no lapse.

## 3. Defects in CVM substrates

- **Counted cubic lattice.** Dislocations have lattice Burgers vectors. Disclinations are 90° rotations, which are
  very costly. A dislocation-melted phase keeps cubic orientational order, so the cubic anisotropy of the curvature
  stiffness (GC104–106, GC182 grid −49 %) can persist.
- **Random Delaunay.** There is no reference crystal, so a "dislocation" is defined by moves, not by Burgers vectors.
  - A flip (2–2 in 2D, 2–3 and 3–2 in 3D) creates or annihilates a 5–7-type coordination dipole, which is the
    amorphous version of a dislocation pair.
  - Deficit angles at edges are Regge curvature, the disclination density. In a flat embedding they are exactly zero
    whatever the flips.
  - So "rebuild in the current metric" is the nematic: flips are free, and disclinations equal the geometry.
- **Free disclinations** would mean the triangulation itself defines the geometry, as in dynamical triangulations.
  Euclidean dynamical triangulations show crumpled and branched-polymer phases, consistent with "liquid, no rigidity".
- **Fixed mesh** = crystal: neither kind of defect moves, so it has a graviton mass. In crystal-gravity terms, GC184's
  shear term (0.27 per volume) against B (3.4·10⁻⁴) gives m_G² = U/(2B) ≈ 400, so m_G ≈ 20 per spacing.

## 4. Prior work

- The catalog has no Kleinert, nematic-gravity, dislocation or disclination study (searched 2026-12-24).
- Related:
  - GC133 and GC137: a Delaunay-in-metric rebuild removes the uniform term for PV-balanced fermions. GC137B1 stopped
    the curved route because re-linking flips make the energy non-differentiable at reachable box sizes.
  - GC177: relaxed springs with rebuilt connections show no uniform term.
  - GC34: Regge (Y1 lattice).
  - GC122: CDT, stopped on cost.
- The curvature stiffness of a rebuilt mesh has never been measured. That is the known obstacle: a flip makes E0 jump,
  so a second difference in ε is not defined sample by sample.

## 5. What a test would look like (not proposed for running yet)

- **Prediction (from §2–3).** On a Delaunay-in-metric rebuilt substrate, the uniform term is zero (known), and the
  tensor stiffness B is about the fixed-mesh value (new). The scalar mode keeps a positive sign (new; it fails to match
  Einstein).
- **The obstacle is flips.** In the nematic, flips are quantum-delocalised, which smooths the jumps. A classical
  stand-in is to average E0 over flip choices or over an ensemble at each ε, and to fit the ε² response of the
  ensemble mean (GC133B did this for the uniform term).
- **What it needs.** A 3D Delaunay-in-metric construction for a non-flat metric. One route is Lawson 2–3/3–2 flips
  from the flat Delaunay, using the in-sphere test in the metric at each face. We don't have this engine. Building it
  is a code job of a few hours. Compute would be small (L 16, as GC182) but noisy: the flip noise sets the sample
  count, and that is unknown.
- **The physics question it would not answer.** Why the vacuum is in the nematic phase (§1 point 4), and the scalar
  sign (§2).

## Reading for the programme

Kleinert–Zaanen supply a clear principle for one of our three requirements. **No shape memory, with curvature
bound to geometry**, is exactly "connections follow the current metric". It is consistent with everything from GC133
to GC184. It does not supply the sign of the scalar sector. That still needs a constraint (lapse) mechanism, which is
GC180's open problem, and no elastic or defect medium gives it.

## Addendum 1 (2026-12-24, after the Codex review, `review/EX-GC185_codex_review.md`)

- **Prior-work correction.** Section 4's "the curvature stiffness of a rebuilt mesh has never been measured" was too
  broad. My check missed three studies:
  - GC139 rebuilt curved cells from exact geodesics. The tensor response matched the continuum, and the conformal
    (scalar) response had the continuum's sign (0.39 ± 0.24 of its size).
  - GC140 found no resolved graviton mass, and one covariant action fitted both channels. Both are 2+1D PV-regulated
    spinors, with local Voronoi stars rebuilt, not a global flip engine.
  - GC147 has selective rebuilding and caching (`src/exgc147.py`).
  
  What is still untested is the regulator-free scalar on a rebuilt 3D mesh. Any such test should reuse
  `src/exgc139.py` and `src/exgc147.py` before a new engine is written.
- **The sign statement, sharpened.** GC139 and GC140 show that a rebuilt substrate can give the Einstein-sign scalar,
  but with PV regulators, that is, negative-weight constituents. That fits section 2 and GC180: a positive-energy
  medium gives a positive-definite kernel, and the Einstein sign needs either negative weights or a constraint.
  Codex's qualification is right. The GR scalar is constrained, not a propagating mode, so an off-shell 3D Euclidean
  energy comparison is not a test of dynamics.
- **Delaunay rebuild versus quantum melting.** I accept Codex's distinction. A prescribed rebuild is at best the
  classical, mean-field limit of a melted phase. It imposes the geometry and does not derive the mechanism. On a
  Poisson network, a flip is not automatically a physical defect.
- **Prior work on quantum connectivity (found after Richard's prompt).** GC32C and GC33A (ChatGPT, 2026-11-22) already
  took up the "superposed connectivity" question (quantum graphity) in CVM terms:
  - GC32C: a positive zero-point (vacuum) energy as a function of which links exist favours deleting links and
    clustering. It favours disconnected blocks over any extended lattice.
  - GC33A: this is a theorem for any fixed Hilbert space with positive link operators (the ground and free energy are
    monotone and concave in the link weights). Half-filled fermion bands also favoured the fragmented comparator. The
    screen graded quantum graphity and Hamma et al.'s evolving-graph Bose–Hubbard model as conditional (their valence
    and loop terms are inputs), and proposed a matrix-model (IKKT) benchmark, GC33B, which never ran.
  
  So a quantum-melting design must say what stops the vacuum fragmenting. Positive vacuum energy alone will not.
  Earlier graphity work from before Model Gc (from other threads, per the PI) is not in this repository.
