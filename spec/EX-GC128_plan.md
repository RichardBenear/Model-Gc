# EX-GC128 plan — where the counting rule comes from: one event = one unit of proper 4-volume

2026-12-09 | EXPLORATORY | Claude | PLAN ONLY, NOT RUN. Richard approved planning this study (thread "Derive the counting rule from events", 00:16 UTC: "Yes go with that plan"). Running it needs his go-ahead and a compute cap. **Requested caps: Stage 1, 1.5 core-h (in-run stop 1.4); Stage 2, 1.0 core-h (in-run stop 0.9); cloud, 4 workers.** CVM (Counted-Vacuum Model), our construction.

Acronyms used below: GR (general relativity), LNO (local normal ordering, GC86), DK (Dirac–Kähler, the CVM's fermion, GC90), DEC (discrete exterior calculus: fields as numbers on vertices, edges and triangles), KG (Klein–Gordon, an ordinary second-order scalar field), EP (equivalence principle), PPN γ (how much space curves per unit of clock slowing; GR has γ = 1, and light bends by (1 + γ)/2 of GR's angle), CDT (causal dynamical triangulations, GC122).

## Summary first

1. **The counting rule follows from three statements about a substrate of events.** (S1) Each event is one fixed unit of proper 4-volume, so counting events measures proper volume (GC121's number = volume, extended to time). (S2) The rules are the same everywhere in proper units: no rule can read the lapse N or a coordinate label. (S3) Every energy term is a sum over events of a local quantity built from that event's neighbourhood (token counts, differences across neighbours, fluxes and circulations). With these, the weight a labelled lattice cell carries is (events in the cell) × (the proper-unit quantity), which is √−g × L, the GR weighting. Rule U, N^(1+ℓ+d(p−1)), is that product written out in the GC37B family of cells (clock N, links 1/N). Part 0 does this row by row: mass, hop, contacts, electric flux on faces, magnetic circulation on plaquettes.
2. **Two earlier readings change.** The derivation says ℓ counts inverse proper lengths (the order of the derivative), not links crossed. The two agree for first-order terms (hops, gauge fields), which are all GC99 and GC101 tested. They disagree for a second-order scalar, so **GC99's conclusion that a counted world has no fundamental second-order scalars does not follow from the substrate.** Stage 1 tests this: forecast, a KG scalar on the substrate bends light-like waves by GR's ×2, not GC99's ×1.5. Second, the d-simplex rule for contacts (GC99, GC100) is how a labelled lattice rebuilds one event's volume, because there a site's proper volume changes as N^(−d). On the substrate one site is already one unit of volume, so a one-site contact is correct.
3. **Light bending of 2 is not produced by counting alone.** On the substrate, bending is (1 + γ)/2 of GR's, where γ is set by how densely the sites are packed in space. Counting fixes how every field sees the geometry; it does not fix the geometry. The ×2 needs γ = 1, which came from the vacuum in GC127 (γ = 1.007), with LNO. So the claim "bending 2 is derived" holds only if LNO is derived too. That is Stage 2's question.
4. **LNO: forecast yes, on average, for a substrate that is random in spacetime, and no otherwise.** LNO removed two things. The vacuum's linear tadpole is the cosmological term, already absent under number = volume (GC121). The uniform mass on the clock-versus-space direction is a lattice artefact (GC127 desk check: tachyonic, 1.51μ). It exists because a regular lattice has a preferred cell shape. A Poisson sprinkling (events placed at random with fixed density) has no preferred shape: its statistics are unchanged by every volume-preserving linear map. So the uniform clock-versus-space cost is exactly zero in expectation, and LNO's subtraction becomes something the substrate does, not a rule we choose. A substrate that is random in space but ticks regularly in time still has a preferred clock-to-space ratio, so it keeps the artefact. Stage 2 tests both in 1+1 dimensions, and checks that the cost also vanishes for long-wavelength (non-uniform) clock-versus-space changes, which is not covered by the symmetry argument.
5. **Why one event = one unit of 4-volume?** The best answer I have is the causal-set one. A regular lattice always picks out a rest frame. A Poisson sprinkling does not (Bombelli, Henson and Sorkin, Mod. Phys. Lett. A 24 (2009) 2579), and for a Poisson sprinkling number = volume, up to √N fluctuations. So "count = volume" is what you get if the substrate is discrete and keeps Lorentz invariance. The remaining postulate is S2, which is the equivalence principle in discrete form. The residue is a random part: per-sample fluctuations of the vacuum energy (a fluctuating cosmological term, as in Sorkin's estimate Λ ~ 1/√N) and of the clock-versus-space cost. Stage 2 measures how that random part shrinks with size.

## Part 0 — the derivation (paper; done in this plan, sympy check at Stage 0)

**Setting.** A labelled lattice cell in d space dimensions with static lapse N and proper link lengths a_i (any static diagonal metric). By S1, the number of events in the cell per unit coordinate time is N·∏a_i / v₀, where v₀ is the 4-volume per event. By S2 and S3, each event contributes the same proper-unit quantity f wherever it is. So the cell's weight is N·∏a_i·f/v₀. Densities are tokens per event, which is tokens per proper volume.

| Term | Proper-unit quantity f (n = tokens in the cell) | Weight N·∏a·f | In the GC37B family (a_i = 1/N) | Rule U | Agree? |
|---|---|---|---|---|---|
| Mass (ℓ = 0, p = 1) | m·n/∏a | N·m·n | N¹ | N¹ | yes |
| Hop along i (first order, p = 1) | n/(∏a·a_i) | N·n/a_i | N² | N² | yes |
| Contact, p densities | (n/∏a)^p | N·n^p·(∏a)^(1−p) | N^(1+d(p−1)) | N^(1+d(p−1)) | yes |
| Electric flux Φ through a face ⊥ i | (Φ/∏_{j≠i}a_j)² | N·a_i·Φ²/∏_{j≠i}a_j | N^(d−1) | N^(d−1) (GC101) | yes |
| Circulation C on plaquette (i, j) | (C/(a_i a_j))² | N·∏a·C²/(a_i a_j)² | N^(5−d) | N^(5−d) (GC101) | yes |
| KG gradient along i (second order) | (Δφ/a_i)² | N·∏a/a_i² | N^(3−d) | GC99's U: one power of N short of covariant (gradient − mass = 1, GC99 A2) | **no** |
| KG mass | m²φ² | N·∏a·m²φ² | N^(1−d) | N^(1−d) | yes |

Readings:
- **Every U factor has a source.** "1" is the event count per coordinate time (the lapse). "ℓ" is one inverse proper length per derivative. "d(p − 1)" is one inverse proper volume per extra density. Faces and plaquettes get their weights from the proper sizes of the cells that hold the flux or circulation (the Hodge weights).
- **The KG row is the one place where the derivation and GC99 differ.** For KG, covariance needs (gradient power) − (mass power) = 2. The substrate gives 2. GC99's U gives 1, because it charges one factor per link crossed, and a squared difference across one link has two inverse lengths. So U, read as "links crossed", is the first-order special case. Second-order scalars are allowed on the substrate.
- **Contacts.** On a labelled lattice, a site's proper volume is ∏a_i = N^(−d) in the GC37B family. A one-site contact misses the volume factor, which is why GC97 and GC100 needed d + 1 sites (GC100: only the triangle fell universally in 2D). On the substrate, every site is one unit of proper volume, so the one-site contact already has the right weight. The d-simplex rule is a rule for labelled lattices, not for the substrate. No run is needed for this: on the substrate it holds by S1–S2 for every N, so the test would only check code.
- **What is still assumed.** S2 (rules are the same in proper units) is the discrete equivalence principle. The geometry (the clock rates and the site packing, hence γ) is not fixed by counting. The fermion spinor structure is not addressed (the DK field is used, as in GC90).

**Stage 0 (seconds, run with production):** sympy check of the table in d = 1, 2, 3 for a general diagonal metric, against covariant actions (√−g ψ̄(eγ∂ + m)ψ with half-density spinors as in GC89, −¼√−g F², KG). Gate A0: every row equals the covariant weight exactly; the KG row differs from GC99's U by exactly one power of N.

## Stage 1 — waves on a counted spatial substrate (requested run)

**Question.** With no N and no length in any rule, only counts, angles and tick rates, do waves see GR's geometry? Does a second-order scalar bend like light?

**Substrate.** Two space dimensions plus ticks:
- Sites sprinkled at random (Poisson) with one site per unit v_s of proper area. In a background whose spatial metric is N^(−2γ)δ_ij, the coordinate density is ρ₀·N(x)^(−2γ). Different backgrounds are drawn from one dense sprinkling by thinning, so they share random numbers.
- Delaunay triangulation of the sites. In 2D, every spatial metric is conformally flat, and the Delaunay edge weights (cot α + cot β)/2 depend only on angles. So they are the same in coordinate and proper terms.
- **Count-only Hodge weights:** every site carries v_s (one unit of area), every triangle carries v_s/2 (a torus has two triangles per site), every edge carries its cotangent weight. No proper length or area is computed anywhere.
- **Ticks:** each site fires at its proper rate, so N_i events per coordinate time. An edge fires at √(N_iN_j) and a triangle at (N_iN_jN_k)^(1/3), the geometric-mean cell rate of GC90. The Hamiltonian is H = Σ_cells N_cell·h_cell, with each h_cell a fixed proper-unit rule.

**Fields (all massless, for bending):**
- (a) **KG scalar** on sites (second order): u̇_i = N_i π_i/v_s, π̇_i = −Σ_e N_e w_e (u_i − u_j).
- (b) **Maxwell** in 2D (one magnetic component): flux on edges, circulation on triangles. This is the faces-and-plaquettes row.
- (c) **DK field** on sites, edges and triangles: first order, D = d + δ with the count-only weights, iψ̇ = N^(1/2) D N^(1/2) ψ. This is the hop row. A 0-form starting packet splits into forward and backward halves; the forward half is read.

**Geometry (as GC98/GC99):** lapse N = 1 − A·exp(−r²/2σ²), A = 0.02, σ = 4. Packet k₀ = 2, Gaussian envelope 6, started at x = −20, impact b = 6, 8, 10. Readout: the angle of the energy centroid over 8 ≤ x_c ≤ 18, minus the flat run. Mean site spacing 0.125 (k₀ℓ = 0.25, as GC99's finer grid), box [−28, 28] × [−16, 24] with a sponge edge.

**Time stepping:** implicit midpoint (Crank–Nicolson), dt = 0.05, one sparse factorisation per run. Random triangulations contain near-degenerate triangles that would force tiny explicit steps; implicit midpoint is stable and conserves energy for linear waves.

**Backgrounds:** γ = 1 (GR, the GC37B family), γ = 1/3 (isotropic number = volume cells of GC127 Part 0), γ = 0 (lapse only, sites uniform in coordinates; the one-site control of GC37B).

**Runs:** KG and Maxwell: 3 backgrounds × 3 impacts × 2 seeds. DK (6× more unknowns): γ = 1 and 0 at b = 8, 10 × 2 seeds. Plus flat runs and uniform-N speed runs (N = 0.99, 1.01). About 75 runs.

**Gates (scored first).**
- **G1, flat:** with no lens, deflection ≤ 2% of θ_Newton(b = 8) (random-substrate scattering), and energy drift ≤ 1e-8.
- **G2, scaling:** in uniform N, coordinate speed exponent = 1 + γ ± 0.03 for each field and background. This holds by construction (the substrate is the same in proper units), so it checks the code.

**Frozen forecasts.**

| | Forecast | Pass if |
|---|---|---|
| P1 | KG scalar bends like light: bending ratio (γ = 1 run / γ = 0 run, same seed) = 2 | 2.0 ± 0.1 at b = 6, 8, 10 (GC99's U lattice gave 1.47–1.54) |
| P2 | Maxwell (faces and plaquettes): ratio = 2 | 2.0 ± 0.1 at b = 6, 8, 10 |
| P3 | DK (hops): ratio = 2 | 2.0 ± 0.1 at b = 8, 10 |
| P4 | Bending follows the site packing: γ = 1/3 background gives 4/3 | 1.33 ± 0.1 for KG and Maxwell at b = 6, 8, 10 |
| P5 | One geometry for all fields: KG, Maxwell and DK ratios agree | within 0.05 at each b |

**Frozen reading.** If P1–P5 pass: count-only rules on a substrate with one site per unit of proper area, ticking at proper rate, give every field GR's coupling to whatever geometry the sites encode, including a second-order scalar. Rule U is the first-order case of this. Bending is set by the site packing (γ), so ×2 needs the vacuum to choose γ = 1. If P1 fails while P2–P3 pass, GC99's exclusion of second-order scalars has a substrate origin that Part 0 missed. If P4 fails, bending is not set by packing alone.

**Cost.** About 75 runs. Development timing (no science, 2026-12-09): Delaunay of 4,000 periodic points 0.17 s, sparse factorisation of a 2D-planar matrix of that size about 1 ms. Production sizes are about 70k sites (420k unknowns for DK), so the estimate is about 1.0 core-h. It will be re-measured on the first production run, and the in-run stop is 1.4. **Cap 1.5 core-h.**

## Stage 2 — does the substrate do LNO's job? (requested run)

**Question.** With nothing subtracted, does the counted vacuum charge anything for a clock-versus-space change of cell shape? The forecast is zero on a spacetime-random substrate, and nonzero on a regular lattice or on a substrate that ticks regularly.

**Setting.** 1+1 dimensions, Euclidean (time counted like space, as in the CVM's 4D vacuum), periodic L × L, one event per unit area.
- **Metric:** g = exp(ε h(x)), with h traceless, so √g = 1 everywhere. Then number = volume holds for every ε with the same points (no re-sprinkling), and changes of ε are pure shape changes.
- **Rules:** the Stage 1 count-only rules (counts on vertices and triangles, cotangent weights from angles in g, Delaunay in g via edge flips on lengths). In 2D the angles carry exactly the shape (conformal) information that number = volume leaves free. This is the 2D analogue of the causal-set statement that order plus number gives geometry.
- **Vacuum:** W = −Σ_k log det(Δ_k + m²) over forms k = 0, 1, 2 (the DK field), with m = 0.5 (mL ≥ 8). By the Hodge decomposition this needs only Δ₀ and Δ₂; the full Δ₁ is used as a gate on small boxes.

**Substrates (same rules, same code):**
- **P:** Poisson in spacetime;
- **S:** split, a 1D Poisson set in space repeated at regular time ticks;
- **R:** regular square lattice (the labelled lattice).

**Deformations:**
- h = σ cos(qx), with σ = clock-versus-space diag(1, −1) or shear (off-diagonal);
- q = 0 (uniform), 2π/L, 4π/L;
- ε = ±0.02, ±0.04 with common random numbers (the same points for every ε).

**Readout:** K(q) per unit area = ⟨W(ε) + W(−ε) − 2W(0)⟩/(ε²·L²), Richardson-combined over the two ε. Errors are from the spread over samples.

**Sizes:** L = 16, 24, 32. Samples: P 400 per L, S 200 per L, R 1. On R and S, shear creates exactly cocircular cells whose diagonal weight goes as |ε|, a kink. Shear there is reported, not scored; clock-versus-space keeps rectangles and is smooth.

**Gates.**
- **G1:** DK log det from Δ₀, Δ₂ equals the full three-form log det to 1e-10 (L = 8, 5 samples).
- **G2:** for uniform deformations on P, the symmetry argument makes K(0) zero in expectation up to e^(−mL) box-shape effects. Pass if |K_P(0)| ≤ 3σ in both directions at L = 32. This checks that nothing in the code is non-intrinsic. A failure means a code fault, not physics.

**Frozen forecasts.**

| | Forecast | Pass if |
|---|---|---|
| Q1 | No long-wavelength clock-versus-space or shear cost on P: K_P(2π/L) and K_P(4π/L) = 0 at L = 32 | \|K_P\| ≤ 3σ for each q and direction, **and** σ ≤ 0.01·\|K_R(0)\| (otherwise UNRESOLVED) |
| Q2 | The regular lattice keeps the cost: K_R(0) ≠ 0, and it persists at long wavelength | \|K_R(2π/L)/K_R(0) − 1\| ≤ 0.1 |
| Q3 | The regularly ticking substrate keeps a clock-versus-space cost | \|K_S(0)\| ≥ 10σ at L = 32 |
| Q4 | The per-sample spread of K_P(0) per unit area shrinks as L^(−1) (random, uncorrelated cells) | fitted slope over L = 16–32 within −1.0 ± 0.15 |

**Frozen reading.**
- **If Q1–Q3 pass:** in 1+1D, a Poisson number = volume substrate does LNO's job without a rule. The vacuum puts no mass on clock-versus-space or shear changes, uniform or long-wavelength, while a lattice with a preferred cell shape, or with regular ticks, keeps the mass. With GC127 (γ = 1 and one G once that mass is removed), this is the chain "random events at fixed density → no LNO needed → γ = 1 → light bends ×2", shown in 1+1D, not 3+1D.
- **If Q1 fails:** randomness removes only the uniform term, and LNO is not derived.
- **Q4** sizes the leftover random part.

**Limits stated in advance.**
- In 1+1D, gravity has no propagating modes. Every traceless h is a coordinate change plus a rescaling, and for a massive field the covariant response begins at q⁴/m², far below this run's resolution. So Q1 tests that no non-covariant mass term exists. It does not test Newtonian strength.
- Power counting for the random part in 3+1D: a white-noise mass on the metric has the same scaling as the Einstein–Hilbert q² term. The noise is therefore marginal, neither dying away nor growing at long wavelength, and its size relative to G is a lattice-scale number that 1+1D cannot give. This is the main open risk for the 4D version.

**Cost.** About 25 vacuum evaluations per sample (three q, two directions, four ε, plus ε = 0). In total about 45k evaluations at roughly 30–50 ms each (V ≤ 1,000), about 0.6 core-h. **Cap 1.0 core-h.**

## How this avoids repeating GC122

GC122 summed over geometries (CDT). There, the clock rate got a cost from entropy, and fixed-time CDT did not track G. Here nothing is summed over geometries. Each substrate sample is placed in a fixed background, and the vacuum is evaluated on it. The only randomness is in where the events sit. Stage 2 asks whether that randomness alone removes the lattice cost that GC127 had to subtract by rule.

## After GC128 (not requested)

If Stage 2 passes, the real test is 3+1 dimensions: GC127's static response on a random spacetime substrate with no LNO, forecast γ = 1 and one G. Two candidate routes:
- a 4D Euclidean Poisson–Delaunay complex with Whitney weights (GC105). DEC weights can go negative on non-well-centred 4D cells; Whitney weights avoid this. It needs Pauli–Villars balancing at ~1e-10 precision on irregular complexes, which no current engine does.
- a Lorentzian causal set with the Sorkin–Johnston vacuum.

Both are multi-day builds. The 2D result and the size of the random part (Q4) decide whether either is worth it.

## Drift check

This is on the mechanism goal. It asks whether "matter's energy is weighted the way GR weights it" is a property of a discrete substrate (events at fixed density, rules blind to location) rather than a rule we chose. Plainly:
- the paper part already shows that the weighting itself follows;
- it also shows that the geometry (γ, hence the ×2) does not follow from counting, and must come from the vacuum;
- Stage 2 tests the one step in that chain that was still a choice (LNO).

## Records and protocol

- Before production: driver `src/exgc128.py` (Stage 0 sympy, Stage 1 waves, Stage 2 vacuum), scorer `src/exgc128_score.py`, a separate recompute `src/exgc128_recompute.py`, and a LOG entry. The recompute builds Stage 1 angles from centroids by a different window and endpoint method, and rebuilds Stage 2 K from stored per-sample W by a separate fit.
- Records `results/EX-GC128/records/*.json` (per run or per sample batch; small). Platform recorded per job.
- Exploratory track: forecasts above are frozen; deviations are disclosed, not re-scored. Closure by the PI only.
