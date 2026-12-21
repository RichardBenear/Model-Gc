# Model Gc: An Investigation of Emergent Gravity, Particle Topology and Inertia

### From reaction–diffusion particles to relativistic topological field configurations and a shared lattice geometry

**Exploration history, version 0.8 (formerly titled the Model Gc white paper; renamed 2026-12-06 at the PI's request), draft revised after Codex's review (2026-12-06). Results through EX-GC121, plus the EX-GC122 design and the Stage 1a engine benchmark.**

Principal investigator: Richard Benear. This edition adds Section 12 (Claude): the counted vacuum as the source of gravity's dynamics, EX-GC84–121, and the EX-GC122 design. Sections 1–11 are unchanged from v0.7 (Codex synthesis through GC83, source revision `33d2077`) except where noted in Appendix C. Section 12 rests on the notes in `results/EX-GC84` to `results/EX-GC121` at the v0.8 source cutoff. [Previous edition](../archive/paper/Exploration_History_v0.7.md)

Every result below except MG195 is EXPLORATORY under `RESEARCH_PROTOCOL.md` and supports no claim on its own. Model
Gc, its variants, the lattice rules, the counting rules, the couplings and the Counted-Vacuum Model (CVM) are our construction. Each statement
points to the record it rests on; Appendix A lists the studies.

**How claims are labelled.** *Demonstrated* means measured in a simulation or calculation and checked against a
prediction. *Imposed* means put into the model by design (an assumption, an assigned parameter or a chosen coupling).
*Interpretation* means a reading of the results that goes beyond what was measured.

**Notation.** S = ∫kGW dV is a particle's G consumption rate (written M in the earlier study notes). M_i is inertial
mass. D_G is the diffusion constant of G. m₀ is the absorption rate of one recoil unit (EX-GC16, 17). In Section 10,
N = 1 + n is the lapse (local clock rate), β the shift, γ_ij the spatial metric, h the lattice spacing, κ = 8πG, and
γ (unsubscripted) the PPN light-bending parameter (GR: 1).
In Section 11, N is again the lapse, read as a local event (firing) rate; β = g₀ᵢ is the shift, carried on links;
P = Im ψ_x†ψ_{x+a} is the link momentum of the lattice Dirac field; the shift obeys ∇²β = λκ j with λ = 4 put in by
hand (GR's value); and R = F₁(V)/[F₁(0)√(1 − V²)] is a normalized moving-to-rest transverse force ratio. Some packet runs use measured energy-center speed in place of nominal V. Unity is the point-body benchmark; the preparation, stress, boundary conditions and force estimator matter for extended bodies. λ is an input and λ* denotes the inferred crossing R(λ*) = 1. For the instantaneous knot measurement we write R₀. In Sections 11.8–11.10, G is the gravitational coupling strength (κ = 4πG in the knot runs); the earlier reaction–diffusion carrier also used the symbol G.

---

## Abstract

We asked whether localized particle structures, first reaction–diffusion particles in the spirit of LaViolette's
Model G and later lattice field configurations, can show gravity, the equivalence principle, spin-like topology and
inertia, and what discrete rule could produce the weak-field metric rather than assume it. Every result is our
construction, and all but one are exploratory.

- **Registered result.** Model G screens its G field exponentially. In Model Gc, a conserved carrier consumed only in
  particle cores, a particle's drift velocity toward lower G falls as 1/d², supported at 1–2% by a registered study
  (MG195). This is an inverse-square drift law, not Newtonian acceleration.
- **Particles and inertia.** A lattice knot keeps its topological degree, has 360°/720° loop classes and a classical
  exchange signature. Absorption from a resting medium gives drag, not inertia. In a reference model (a Skyrme soliton
  with its own Nordström scalar gravity, coupling *imposed*), inertial mass equals rest energy, binding energy
  gravitates and two knots attract at 0.90–0.96 of Newton. Scalar gravity does not bend light.
- **Strongest conditional weak-field benchmarks.** On one shared lattice geometry, a Regge-type gravity energy gives
  linearised GR's static field exactly, and GR's light bending follows from two stated rules. The original shift
  action has a growing vacuum mode; its staggered successor (Y1) passes the tested linear checks. The geometry, the
  clock rule and the actions are *imposed*.
- **Event counting (Section 11).** With clocks as one-site events at a supplied lapse rate N and signals as two-site
  coincidences, the bending ratio is 2.04 relative to a one-site signal. The absolute angle exceeded the GR target
  by 9.6% at the finest spacing tested. With lattice Dirac matter, a declared model recovered its input G to 3 × 10⁻⁵
  and one relative light cone. Its falling probes reached 0.77–0.86 of the registered comparator, and its field speed
  was 1.078. A momentum-sourced link shift with an *imposed* multiplier λ = 4 brought a co-moving pair's force ratio
  from 1.115 to near unity at one speed and depth. As local events it gave axial spin precession within about 1% of
  the weak-field rate in a one-way, pre-reflection test. Weighting the shift's source by the two-site coincidence
  rate reduced a depth trend in that ratio 4.5- to 37-fold, depending on the fit window. A compensating multiplier
  near 4.26 is a calibration of this finite-lattice experiment, and it depends on speed and on the packet
  normalisation.
- **Moving bound matter.** Two reference Skyrme knots give an attractive field-induced force after subtraction of the direct matter interaction. A held-out force-ratio prediction of 1.004659 gave 1.004740. At imposed λ = 4 the extrapolation over four spacings and three field strengths gives 1.00166, within the exploratory band 1 ± 0.003 for this instantaneous transverse observable.
- **Internal stress.** Compressed and stretched knots prepared with the same rest energy differ in initial lapse charge by about 21% of that energy under the supplied coupling. After release their mean core charges approach one another over one window. A momentum balance measured across lattice faces accounts for the early drift of the dilation identity. Long-time cancellation of the excess stress remains under test.
- **Induced gravity from the counted vacuum (Section 12).** With no gravity action put in, the vacuum of counted lattice matter (the Counted-Vacuum Model, CVM) supplies gravity's dynamics:
  - an attractive lapse stiffness;
  - forces between bodies forecast from the empty-sea kernel, including 1/d² between two knots with a 4.4% active/passive gap;
  - the equivalence principle for stressed knots, with gaps falling as h²;
  - one counting rule for matter and light.

  With Pauli–Villars-regulated spinor matter, the *gradient* (two-derivative) part of the induced tensor response is close to linearised GR: one G (2K₊/K_N = 0.245–0.250) and derivative speed ratios of 0.98–1.00. These numbers describe the response after its constant part is subtracted. The raw response still carries a uniform tensor term: in the best design Π(0)/F(0) ≈ 0.053 in lattice units, so at q = 0.01 the constant term is about 530 times the derivative term. The no-ghost result now covers both polarisations at nonzero momentum (normal-residue graviton on the light cone, GC124) and positive spectral weight of the spinor fermions on an exact periodic-time lattice (GC126, with a consistent centre-placed spin-connection vertex); the raw uniform term shrinks as all masses fall relative to the lattice (m_g/μ 2.98 → 2.05 over a factor 2, GC124), so it is a lattice artefact rather than a tuning problem. The gauge identity holds at a few per cent on the tested directions. A massless raw spectrum is a continuum-limit trend, not a lattice result, and the physical status of the signed PV regulator fields is open. The PV-weighted entanglement entropy per unit area matches the induced 1/G to −1.6% and +3.7% for two designs (+12.8% for a third), which supports a match of continuum coefficients, not yet the entropy of a physical subsystem. The covariant vacuum energy is identified in the volume direction; fixing each cell's proper volume removes it, but not the lattice tensor term, and does not by itself fix Λ. The metric itself is still a prescribed field on a labelled lattice.
- **Open mechanism.** Why local rates (the metric) exist at all, rather than being supplied, is the remaining question; the EX-GC122 design argues it requires sums over unlabelled cell complexes. A first 2 + 1 D causal-triangulation engine passes its validity gates but does not yet reproduce the published benchmarks (Section 12.9). Why a microscopic substrate should supply the counting rule and the matter spectrum also remains open. The knot studies employ reference matter; connecting these results to the original carrier remains a separate task.

---

## Principal findings

| Finding | Status | Evidence |
|---|---|---|
| Long-range (1/r) gravitational sourcing and an inverse-square drift law can arise from localized particle structures with a conserved, core-consumed carrier | Demonstrated; one registered study | EX008–EX010, MG195, EX-GC09 |
| Classical spin-like topology (360°/720° loops) and an exchange signature can coexist in a lattice particle that also carries a gravitational source | Demonstrated (classical) | EX-GC08, EX-GC12–15 |
| Rest-frame absorption drag obstructs Newtonian motion in the tested model | Demonstrated under the assumed drag law | EX-GC17–24A |
| Conservative, relativistic field configurations are a promising alternative | 1+1 D external-potential check | EX-GC25 |
| A topological particle with its own scalar gravity: rest energy = inertial mass, binding energy gravitates, 1/r self-field, drag-free coasting, mutual ~1/d² attraction | Demonstrated in a reference model (Skyrme + Nordström), weak coupling, one or two resolutions | EX-GC26A–F |
| Vacuum zero-point, induced-gravity and causal-rule routes do not by themselves give a common metric coupling; a universal source must make the clock part respond to total energy | Exploratory screens and exact counterexamples (mostly ChatGPT) | EX-GC27–33 |
| One shared lattice structure (lapse, shift, Regge edge lengths) gives a strong weak-field benchmark: common light cone and energy as the clock source (by construction), γ = 1 from two stated rules, GR's static field exactly from a Regge energy, gravitomagnetism for a prescribed moving source | Demonstrated at linear order on a flat background; registered failures recorded (Section 10, Appendix B) | EX-GC34A–E |
| Staggered Y1 geometry provides a usable weak-field benchmark, with exact linear identities and approximate nonlinear conservation | Tested in vacuum and with weak scalar sources. The exact nonlinear candidates failed | EX-GC34I–Z |
| Weighted projection restores the reciprocal scalar constraints at accepted steps and reduces tidal error under refinement | Compensated periodic scalar benchmark with measured corrections and unresolved exact source conservation | EX-GC35A, C, E, G |
| A local fixed-dependency scheduler reproduces the one-way linear Y1 stencil | Bitwise agreement across tested legal schedules and a schedule-dependent stale-read control | EX-GC35F |
| With a supplied lapse and substrate, requiring two neighbouring events gives a bending ratio of 2.04 relative to a one-site signal; the absolute angle exceeded the GR target by 9.6% at the finest spacing (registered FAIL). On a random network delays transfer, bending was inconclusive, and shared site clocks changed the delay. The slowness-transport model predicts PPN β = 1 analytically | Exploratory | EX-GC37B, 40B, 41, 49 |
| One declared model (Dirac matter, coincidence-carried slowness, light): effective G equal to the input to 3e-5; field and light arrival slopes equal to 0.1%; absolute field speed 1.078 (FAIL); probe accelerations 0.77–0.86 of the comparator (FAIL); β ≈ 1.06 as registered, 1.00 after post hoc charge normalisation | Exploratory, separate observables | EX-GC48–51 |
| A momentum-sourced link shift (λ = 4 imposed) brought the co-moving pair ratio from 1.115 to near unity at one speed and depth. As local events, in a one-way pre-reflection test on axis, a prescribed spinning source precessed a probe at 1.0012 (spin) and 1.0072 (total J) of the weak-field rate; timing slopes 0.89/0.83 and an off-axis J prediction (41% off) failed | Exploratory | EX-GC52–61 |
| Weighting the shift's momentum source by the two-site coincidence rate N_xN_{x+a} reduced the depth trend of the pair ratio 37-fold (full fit) or 4.5-fold (t ≥ 2); values cluster near 1.008, not 1. A compensating multiplier near 4.26 predicts a held-out depth at V = 0.2 and is stable under one refinement, but depends on speed and packet normalisation. The reciprocal version overshoots | Exploratory | EX-GC65–68 |
| A single-knot baseline and a separation scan isolate an attractive field contribution between reference knots. At rest its fitted exponent is −1.997 over three distances. At imposed λ = 4 the weak-field continuum extrapolation of the moving/rest ratio is 1.00166 | Exploratory; specified preparations, transverse motion, u = 0.2 | GC78–81, Section 11.9 |
| An equal-energy deformation changes the static lapse source by about 21%. Core averages approach the relaxed reference during release. Face flux and a finite-grid residual account for the early dilation drift | Static charge conditional on the source rule; long-time cancellation and radiation weight unresolved | GC82–83, Section 11.10 |
| The counted matter vacuum gives the lapse a positive (attractive) stiffness; with local normal ordering a source gives the periodic Poisson field; the sign depends on the regulator's curvature coupling, and a Dirac–Kähler field needs no regulator | Exploratory; LNO chosen | EX-GC85–90, Section 12.1 |
| The empty-sea kernel forecasts N-mediated forces with no fit: planar defects 0.7%, 3D point sources 1.7% (with a direction-dependent sign), two knots 1/d² (exponent −2.007) at 4.4% below the active-charge forecast | Exploratory; one prospective pass, sign pattern explained | EX-GC91–95 |
| Stressed knots satisfy the equivalence principle as h → 0 (passive → active charge, Laue inertia 0.1%, third-law forecast 0.017%) | Exploratory; extrapolation rule disclosed as weak | EX-GC96 |
| One counting rule (lapse × proper cell geometry) gives covariant weights for every fermion and gauge term and for light; contacts must span a d-simplex | Exploratory | EX-GC97–101 |
| A supertrace-balanced counted vacuum with spinor-coupled Pauli–Villars matter gives two-derivative tensor coefficients close to linearised GR: one G (0.245–0.250) and derivative speed ratios 0.98–1.00 after the constant term is subtracted; no ghost below the PV threshold (both polarisations at nonzero momentum, positive spinor spectral weight on an exact lattice, GC124–126); gauge residuals 2.6–4.6% (two directions, L = 16) | Exploratory; L ≤ 32. The raw uniform tensor term dominates at small q (Π(0)/F(0) ≈ 0.053); it shrinks with the masses relative to the lattice (GC124), so masslessness is a continuum-limit trend | EX-GC108–126, Section 12.5–12.7 |
| The PV-weighted, taste-matched planar entanglement entropy per unit area matches the induced 1/G from a different lattice (−1.6% and +3.7% for designs that cancel M⁴ ln M²; +12.8% for M6, a lattice term) | Exploratory; supports a continuum coefficient match; different regulators; PV entropies formal, so not the entropy of a physical subsystem | EX-GC120 |
| The covariant vacuum energy sits in the trace (volume) direction and matches the continuum value to 6–18%; with fixed cell volume it cannot act on volume-preserving shear and is constant | Paper check with exact uniform-metric calculation; the lattice tensor term survives, and a global count alone does not fix Λ | EX-GC121 |
| The original shift kinetic action has an exponentially growing vacuum mode (the re-slicing direction, off the lattice axes), so the linear dynamics is not stable GR | Found by ChatGPT's review, confirmed post hoc; growth rate ≈ 1.4–2.1 k, not shrinking with spacing | EX-GC34E (post hoc) |

---

## 1. Background and motivation

**Model G and the hypergraph programme.** LaViolette's Subquantum Kinetics describes particles as Turing-type
dissipative structures in a reaction–diffusion "ether" (Model G). The parent repository (RichardBenear/ModelG) mapped
Model G onto discrete token and hypergraph rules and tested, under pre-registered gates, whether the rules reproduce
Model G's particles. The long-term aim is a link to quantum mechanics and gravity, which is why causal invariance of
the rule set matters (Wolfram 2020).

**Why Model G has no long-range gravity.** Two separate findings from the parent programme (EX002) matter here.
- **Screening.** The bulk reaction terms of Model G (G is made and lost everywhere in the ether) give the G field a
  finite decay rate: a particle's G tail decays as e^(−0.514r)/r. This is what removes long-range gravity. A broadened-core
  variant that did produce a net G deficit (−1.84) still had the same exponential tail.
- **Zero net disturbance.** The rate equations also imply the identity (q − g·p)∫φ_G = 0 in any dimension, so a
  stationary particle of the original model has no net G disturbance at all.
 Near-marginal ethers (EX003), growth (EX004) and variants (Model G-2 and a
hybrid; EX005–EX007) gave only screened wells, some repulsive and some weakly attractive (`docs/lineage/`).
LaViolette's 1/r gravity assumes a net, unscreened exterior G deficit; the bulk reactions screen it, and the identity
rules out a net deficit for stationary particles of the original model.

**The design that followed.** Within a diffusion-based construction, a 1/r field in 3D needs a carrier with no bulk
source or loss (so nothing screens it) and a net sink inside the particle. That is Model Gc. This is not the only route
to a 1/r field: EX-GC25 (Section 7) points to a lossless field disturbed by the particle, with no consumption.

![Figure 1](figures/ModelG_vs_Gc_particles.png)

**Figure 1.** Model G versus Model Gc particles (steady 3D radial solves, EX002 and EX008). Left: in Model G the far G
field oscillates and decays exponentially (screened). Right: in Model Gc the far field follows S/(4π D_G r) out to the
boundary.

---

## 2. Model Gc

Definition: `spec/MODEL_Gc.md`. Gc1 (gravity only):

```
X_t = D_X ∇²X + A − (1+B)X + X²Y + c_x k G W
Y_t = D_Y ∇²Y + B X − X²Y + c_y k G W
W_t = D_W ∇²W − W + c Y W² − W³
G_t = D_G ∇²G − k G W
```

X and Y form a Brusselator ether (A = 140/9, B = 29, D_Y = 12). W is a core species that is zero in the ether
(c·Y₀ = 1.86 < 2) and is sustained inside a particle. G is conserved in the bulk, held at G∞ = 1 far away, and consumed
only where W is present; consumed G feeds X or Y. Outside the core, D_G ∇²G = 0, so

  G(r) = G∞ − S / (4π D_G r),  with S = ∫kGW dV.

All Gc1 studies used D_G = 1 unless stated; the wave-medium studies (EX-GC20 to 24) used other effective diffusion
constants. Gc2 adds a conserved signed carrier C and two core types that make or consume it, as a charge analogue
(EX010).

---

## 3. Gravitational sourcing and the inverse-square drift law

| Study | Result | Record |
|---|---|---|
| EX008 | Stable 3D particle. Far field G∞ − S/(4πr) to 1e-6, independent of domain size. Linear response: the particle drifts toward lower G. | `results/EX008_longrange/` |
| EX009 | Direct axisymmetric pair solve: approach speed 0.984–0.986 of the 1/d² prediction at d = 20–30. Short-range Turing repulsion near d ≈ 8. Interaction ∝ k², 1/r range down to k = 0.001. | `results/EX009_followups/` |
| EX010 | Gc2: tuned mirror charges repel/attract as like/unlike. With G added, every type drifts toward lower G; mobilities within 1–2%. Reciprocity is tuned at one point, not built in. | `results/EX010_charge_gravity/` |
| **MG195** (confirmatory, PI closed) | Registered in advance. **P1, P2 SUPPORTED** (v/prediction 0.98–0.99, fitted exponent 1.98). **C2** (Yukawa control) **PASS**. **P3 UNRESOLVED**: at weak coupling (k = 0.05) the registered null floor, set by a short-range Turing tail in the k = 0 null control, exceeded every P3 predicted signal. | `results/MG195_inverse_square/` |
| [EX-GC09](https://github.com/RichardBenear/Model-Gc/tree/main/results/EX-GC09) | On a 3D lattice (h = 0.5), as whole tokens, the far G deficit matches the lattice point-sink field within 1–4%. Survives at Ω = 1000 (S −6%) and 300 (−20%) over T = 30, fades at 100, dies at 30: about 10⁴ core tokens needed. | `results/EX-GC09/` |

**What this establishes and what it does not.** Gc particles are overdamped: they move at a velocity proportional to
the local G gradient. MG195 therefore establishes v ∝ 1/d², the spatial law of the interaction. It does not establish
a ∝ 1/d², which would need particles with inertia (Section 6).

![Figure 2](figures/MG195_inverse_square.png)

**Figure 2.** MG195: pair approach speed against the 1/d² prediction (left) and the ratio (right; band = registered
5%, scored at d ≥ 22). P1 and P2 lie at 0.98–0.99. P3 (k = 0.05) lies below the registered null floor (dotted line, left)
at every separation, so it is the registered UNRESOLVED case; it also leaves the band at d = 18–22. C2 is the screened (Yukawa) control.

*(Interpretation.)* Model Gc's gravity is a sink-flow (Le Sage-like) mechanism: the field is a steady inflow of a
conserved carrier toward consumers. This is what gives true 1/r range, and, as Section 6 shows, also what causes the
inertia problem.

---

## 4. The equivalence principle

### 4.1 In Gc1, free fall depends on particle type and binding

| Study | Result | Record |
|---|---|---|
| [EX-GC01](https://github.com/RichardBenear/Model-Gc/tree/main/results/EX-GC01) | v_i = μ_i S_j/(4πd²) within 1–2%. S_a v_a = S_b v_b only when mobilities match; a particle with doubled k falls 1.8× faster. | `results/EX-GC01/` |
| [EX-GC02](https://github.com/RichardBenear/Model-Gc/tree/main/results/EX-GC02) | *Demonstrated:* an effective inertial response from internal core dynamics. A slow core species makes the drag fall linearly with its response time, and a direct time response confirms an effective mass. It needs tuning near a type-dependent threshold (17.5–40), so free fall is not universal. | `results/EX-GC02/` |
| [EX-GC03](https://github.com/RichardBenear/Model-Gc/tree/main/results/EX-GC03) | Active and passive gravitational coupling agree within 5%, but drag is set by the shared X/Y core, so drift speeds spread 35%. Tuning a slow G brings this to 4–5%, only by tuning. | `results/EX-GC03/` |
| [EX-GC04](https://github.com/RichardBenear/Model-Gc/tree/main/results/EX-GC04) | Identical particles bind at d = 7.145 (and 10.11); the bound pair drifts at 0.939 (0.972) of a single particle's speed because consumption depends on local G (dS/dG = 4.58). | `results/EX-GC04/` |

### 4.2 The recoil rule: a universal response per unit of imposed inertia

EX-GC16 replaced G-dependent consumption with fixed-rate absorbers that are pushed along the arrival direction of the
tokens they absorb (token lattice, Ω = 1000 tokens per site). The particles were held stationary while the recoil
force was measured, and inertia proportional to the number of absorbing units was *imposed*.
- **Weak regime.** Five particle types had a recoil response of m₀E/3 per unit of imposed inertia (m₀ = 50, local
  depletion about 1%). Four agreed within 0.3–0.4%. The double-rate type was 1.8% high, within its statistical
  uncertainty (±5.7%, 1 SEM). The EX-GC16 note's summary "within 0.2–0.5%" overstated this for that type.
- **Pairs.** Two absorbers felt equal and opposite forces. These matched the lattice mean-field prediction within 1–3%
  at d = 2–4 and 9–11% (1σ) at d = 6–8; the prediction tends to m₀²/(12πΩd²). The source strength and the response
  strength are the same number, m₀.
- **Strong regime.** At m₀ = 500 (13% depletion) the response was 2–7% above m₀E/3, ordered by how concentrated the
  consumption is, as the mean field predicts. This is a self-energy (Nordtvedt-type) violation that scales as m₀/Ω.

This is a universal recoil response, not yet an independently derived equivalence principle, because the inertia was
imposed. Record: `results/EX-GC16/`.

---

## 5. Topological origins of spin-like behaviour and exchange statistics

### 5.1 Route 1, a rotating particle: did not work
No non-round core mode of Gc1 oscillates (EX-GC05). A slow core inhibitor ("Gc3") gives a breathing clock, not
rotation (EX-GC06), and in 3D time runs the breathing grows until the core collapses (EX-GC07). Each fix adds another
tuned ingredient.

### 5.2 Route 3, structure in the lattice
- **Belt trick (EX-GC08).** Each node carries one of the 24 rotations of a cube plus an SU(2) "lift" (48 elements).
  A local three-node no-cut rule (short lifts must compose around every triangle) gives a conserved Z₂ index: one turn
  stays tangled, two turns untangle. Pairwise rules leak or freeze.
- **Tokens and tether (EX-GC09, EX-GC10).** With the particle tethered by its own G supply, a one-turn twist collects
  next to the core and lowers S by 7.9%; two turns untangle (S within 0.6%). The twist is imposed by hand and the
  coupling strength is chosen.
- **No exchange sign from a tether (EX-GC11).** The frame-field tether has no identity (paths through it can be redrawn
  around a core), so swapping particles changes nothing. A field version of spin–statistics needs the particle itself to
  be a topological soliton.

![Figure 3a](figures/EX-GC08_belt_trick.png)

**Figure 3a.** EX-GC08: discrete belt trick. With the three-node rule, a one-turn twist stays tangled and two turns
anneal to zero (left); pairwise rules fail (right).

### 5.3 The particle as a knot
- **A stable lattice knot (EX-GC12).** A degree-1 texture (a "hedgehog" rounded to the 48 lifts) relaxes under the
  three-node rule to a compact knot of about 150 mismatched edges. Its degree stays exactly 1. Under a pairwise rule it
  unwinds. Two same-sign knots keep degree 2.
- **Exchange signature (EX-GC13).** Each loop of configurations was classified by its topological class (Figure 3b).
  A 360° turn and a swap of two knots are both non-contractible; a 720° turn, swap plus 360°, and a degree-2 knot turned
  by 360° are contractible. All 24 computations agree with Finkelstein & Rubinstein (1968), and each loop can be carried
  out on the lattice by allowed moves.
- **The knot as a Gc particle (EX-GC14, EX-GC15).** W autocatalysis is gated by the smoothed knot density, and the knot
  is pulled toward W (energy −λΣWρ); both couplings are *imposed*. The knot carries a stable Gc particle that sources the
  1/r field (within 0.1% of a lattice point sink); without a knot the particle dies. At h = 0.25 the knot particle
  drifts at −4.998×10⁻⁴, identical to a plain Gc particle to four digits and within 2% of the continuum value. Without
  the pull (λ = 0) the knot shrinks and the particle dies.

![Figure 3b](figures/wp_loop_classes.png)

**Figure 3b.** EX-GC13: topological class of each loop, for three independent regular values (1 = non-contractible,
0 = contractible). The swap of two knots falls in the same class as a 360° turn of one knot. Made by
`src/whitepaper_figures.py` from the EX-GC13 records.

![Figure 4](figures/ModelGc_topological_particle.png)

**Figure 4.** Conceptual illustration (not simulation data) of the topological particle. (A) The degree-1 frame
texture. (B) The coupled Gc particle: a W-rich reaction core inside the texture, consuming G, with the G depletion field
and the inward G flux around it. In EX-GC14/15 the knot gates the core's autocatalysis and is pulled toward the
core.

**How the knot rule works.** Moves are proposed at random and accepted by a Metropolis test on a mismatch count
(neighbour pairs holding different rotations) at temperature 0.6, in checkerboard order. The starting knot is built by
hand. The rule is local and stochastic, not a deterministic rewriting rule, and has not been tested for causal
invariance (`src/exgc12_soliton.py`, `src/exgc14_knotgc.py`).

### 5.4 What is and is not shown

| Property | Demonstrated? |
|---|---|
| Degree-one topological structure | Yes |
| Conserved topological degree | Yes, under the tested rules |
| Non-contractible 360° rotation loop | Yes |
| Contractible 720° rotation loop | Yes |
| Topological exchange signature (swap in the same class as a 360° turn) | Yes |
| Intrinsic angular momentum ħ/2 | No |
| Quantum exchange phase of −1 | No |
| Physical fermionic statistics | No |

The correspondence with Finkelstein–Rubinstein topology is substantial, but no quantum particle has been constructed.
Turning the classical loop class into a phase would need a quantum version of the rule.

---

## 6. The inertia investigation

### 6.1 Absorption gives drag, not inertia (EX-GC17)
A particle moving through the token gas meets more tokens from ahead. Per unit of imposed inertia the resulting drag is
γ ≈ m₀/6 (within 1–2% at m₀ = 50). Because drag and the gravitational push both come from absorption, the terminal
drift speed is universal (within ±2% of 2E, even where the push alone differs by 7%). The response to acceleration has
the wrong sign for inertia (κ/γ ≈ 0.01–0.07, anti-inertial). So the medium gives Aristotelian, not Newtonian, motion.
*(Interpretation.)* This is the classic objection to Le Sage-type gravity, found here in a concrete model.

### 6.2 Moving the particle as one body
- **EX-GC18 (failed).** Applying the recoil to the knot tears it off the core; pushing W locally squeezes the core. A
  reaction–diffusion pattern has no variable that carries momentum.
- **EX-GC19.** A flow field V, carried by the pattern, lets the particle accelerate as one body; K = 0.2 and 0.4
  particles accelerate within 4%. Cohesion is needed or the core is crushed. The knot cannot keep up.
- **EX-GC20/21.** G as a wave (telegraph equation); a knot carried with the flow stays within one lattice step.
- **EX-GC22 (ChatGPT).** Most of the coasting loss in EX-GC19/20 was a defect of the flow model: the transport term
  (V·∇)V was missing. Our earlier "accretion drag" interpretation was withdrawn and errata were added.
- **EX-GC23 (ChatGPT).** With (V·∇)V the particle coasts. The strong particle keeps 97.06% of its internal speed over
  20 units (73.91% without the term), and its core travels 0.963 of the ideal distance; a weak particle keeps 99.81%.
  A 2.5% slip remains. The inertia is *imposed* (τ = 20), and the head-on absorption drag of Section 6.1 was switched
  off.

### 6.3 The medium's own inertia under the assumed absorption-drag law (EX-GC24A, ChatGPT)
For a prescribed source moving through the wave medium, the reactive (added) mass is positive when damping is weak and
negative when it is strong, consistent with the anti-inertia of EX-GC17. Two values should be kept apart. The analytic
lossless mass in an infinite domain is S²/(6π^{3/2}c²σ) = 0.265 at the reference settings. The reactive coefficient
measured in the finite box (L = 32, τJ = 20, ω = 0.003) is 0.231, and 0.2312 with the actual 1/G weighting; the
coasting times below use the latter. Combined with the head-on drag b = S inherited from EX-GC17, the
characteristic coasting time m/b_total is 0.0433 time units for the reference particle (S = 5.32) and 0.00217 for a
weak one (S = 0.266). The EX-GC23 runs lasted 20 units, and with imposed inertia the particle kept 97% of its speed over
that time. The added mass also scales as S² while gravitational sourcing scales as S, so it could not be a universal
mass.

This is a **conditional negative**: it holds under the assumed absorption-drag law and for a prescribed source. It does
not rule out every possible form of field-generated inertia. Records: `results/EX-GC24/`,
`review/EX-GC24A_claude_review.md`.

![Figure 5](figures/wp_coasting_times.png)

**Figure 5.** (a) Characteristic coasting times in Model Gc, from two different measures. Blue: EX-GC23, inferred from
measured speed retention with imposed inertia and no head-on drag (time = −20/ln(speed retained over 20 units)).
Red: EX-GC24A, derived from the reactive-mass-to-total-drag ratio m/b_total. (b) EX-GC25: measured fractional speed
change of 1+1 D kinks against lattice spacing. Panel (b) is a different model in different units and is shown only to
show the trend with resolution, not as a coasting time comparable with (a). Made by `src/whitepaper_figures.py` from
the committed records.

---

## 7. The rest-frame obstruction and a frame-free alternative (EX-GC25)

### 7.1 Why consumption-based gravity needs a rest frame
A conserved carrier has a density and a flux that form one four-vector. A uniform background density is that vector
pointing purely in time, which is true in one frame only. A particle moving through it at speed u meets a flux G∞u,
and absorbing that flux costs momentum. This is the drag of Section 6.1. Within the net-absorption mechanism studied here
(a conserved carrier drawn from a uniform background), no choice of medium dynamics removes it. *(Interpretation.)*
In that mechanism, gravity from net absorption and Newtonian inertia without a preferred frame are incompatible. Other
mechanisms are not excluded by this argument.

### 7.2 A frame-free design principle
- A constant scalar field value is the same in every frame. If G is a scalar field with vacuum value G∞ and a lossless
  wave equation, a particle disturbs it, and the static disturbance obeys Laplace's equation, so a 1/r field is
  possible. Like sources of a scalar field attract.
- A particle in uniform motion would carry a Lorentz-contracted copy of its field, with nothing to drag on.
- If G couples to the particle's energy (the trace of its energy–momentum tensor, Nordström 1913), von Laue's theorem
  makes the gravitational source strength of any stable, localized, static object equal its rest energy, which is its inertial
  mass. This would hold for every particle type and for bound composites including their binding energy, and would
  answer Section 4.1.

Universal energy coupling is a **design principle** here, not an emergent result: it is chosen, and the theorem then
guarantees universality.

### 7.3 What EX-GC25 demonstrated (1+1 D)
Relativistic φ⁴ kinks stood in for particles; they are not Gc particles.
- **External potential, energy coupling.** Four kinks with rest energies 8× apart fell at 0.9987–0.9995 of the predicted
  universal rate.
- **External potential, other coupling.** With a source strength not tied to energy, fall rates spread by a factor of 16,
  matching Q/M within 0.8%.
- **Coasting.** Launched at half the wave speed with no potential, kinks lost 2×10⁻⁵ to 2×10⁻⁴ of their speed over 200
  time units, shrinking with lattice spacing. A kink only 1.8 lattice spacings wide lost 14%: the lattice itself is a
  rest frame.

It did **not** demonstrate a particle generating its own gravitational field, carrying that field while moving, or
interacting gravitationally with another particle; EX-GC26 (Section 8) tests those in 3D. Record: `results/EX-GC25/`, figure
`paper/figures/exgc25_framefree.png`.

### 7.4 What the change would cost
- **G is no longer conserved or consumed.** The 1/r field becomes a static disturbance, not a flow. This is a new
  model, not a repair of Model Gc.
- **No persistent drag from a background rest frame.** The requirement is that uniform motion feels no persistent
  drag from a background frame. A closed conservative system may still radiate energy while conserving total energy and
  momentum. Friction against a fixed background or a heat bath does define a rest frame, so neither the dissipative
  reaction–diffusion core nor the present Metropolis knot rule qualifies as it stands. The knot is the natural particle, but it
  needs a reversible, momentum-conserving rule (and in 3D a Skyrme-type term for stability; Derrick 1964, Skyrme 1961).
  EX-GC26 uses a continuous field on a lattice for this, not a token rule.
- **Scalar gravity is incomplete.** Nordström's theory gives Newton's law and the equivalence principle, but it
  predicts no light bending and a perihelion shift of the wrong sign. A full theory needs a tensor part.
- **Discreteness is a rest frame.** Drag returns for particles near the lattice size. That causal invariance restores frame
  independence at large scales in Wolfram-style models is a research hypothesis. It has not been shown to guarantee
  Lorentz invariance in our models, and it is untested here.

---

## 8. A self-gravitating, frame-free topological particle (EX-GC26)

EX-GC26 tested steps 1–7 of the v0.3 research direction in one reference model. **This is not Model Gc.** It drops the
consumed carrier altogether. The particle is a Skyrmion (Skyrme 1961), a degree-1 knot of a unit four-vector field
φ ∈ S³, with energy E = E₂ + E₄ from a quadratic (sigma-model) term and a quartic (Skyrme) term. Gravity is a
Nordström scalar Φ that enters the action through the metric e^{2Φ}η. Because the quartic term is conformally
invariant, only the quadratic term is weighted, by W = e^{2Φ}. The field has its own lossless wave action, so knot and
field form one conservative system:

```
L = L_Skyrme[φ; W = e^{2Φ}] + Σ h³ (Φ̇² − |∇Φ|²) / (8π G_N)
Φ̈ = ∇²Φ − 4π G_N ρ,   ρ = 2W(e₂ − k₂)/12π²   (e₂, k₂: gradient and kinetic densities of the quadratic term)
```

The energy coupling is *imposed* (Section 7.2). What the runs test is whether a lattice particle actually realises its
consequences. All runs use c = 1, energies in units of 12π², a cubic lattice of spacing h = 0.2 (some at 0.15), RK4
with projection onto S³, and fixed-vacuum box walls. Plans and pass criteria were logged before each run. Studies 26A2,
26B, 26B2 and 26B3 were designed and run by ChatGPT with Claude's review. The others were run by Claude; 26E2, 26D and
26F ran on the PI's PC.

### 8.1 The particle (26A, 26A2)

- **Stable and lossless.** The lattice Skyrmion holds its degree (the geometric degree is exactly −1; 26A2). Its total
  energy is conserved to 3e-10 while it is shaken. After a kick it settles back to its rest energy (to 2e-7). A start
  with no knot dissolves.
- **Rest energy.** E = 1.202 (h = 0.2) and 1.217 (h = 0.15), extrapolating to within 0.75% of the radial value 1.231
  (the topological bound is 1).
- **The lattice breaks scale balance.** E₂/E₄ = 0.88 (h = 0.2) and 0.93 (h = 0.15) instead of 1 (Derrick 1964). This
  matters below: on the lattice the knot's gravitational charge is 2E₂/E instead of 1.
- **26A fully met 4 of its 8 registered criteria and one partly.** The shortfalls (fractional finite-difference degree, Derrick
  balance, an unconverged lopsided start) were traced to lattice and measurement effects (26A2). 26A also used
  2.4 core-hours, over the 2-hour cap (logged).

### 8.2 Inertia equals rest energy (26B, 26B2, 26B3; ChatGPT)

- **Lorentz-boosted knots carry the right energy and momentum.** H/(γE₀) is within 0.02–0.8% of 1 for u = 0.1–0.5.
- **The energy moves slightly slower than P/H.** Along a lattice axis the centroid speed is 0.982–0.993 of P/H. 26B2
  traced this to the lattice: the exact discrete energy current J differs from the momentum P at order h². A
  mirror-symmetric eight-orientation stencil removed the spurious transverse momentum (by a factor of about 2 million)
  but not this gap.
- **Inertial mass, measured independently by applying a force (26B3):**

  | | h = 0.2 | h = 0.15 |
  |---|---:|---:|
  | momentum ÷ (γ v E₀) | 1.001 | 0.997 |
  | force ÷ (acceleration E₀) | 1.042 | 1.018 |
  | momentum gained ÷ impulse | 0.965 | 0.982 |

  The direct mass equals E₀ to 0.3%. The force-response systematic of 2–4% shrinks with h roughly as h². This meets the
  v0.3 requirement that M_i be measured independently of E₀ (Section 10 of v0.3).

### 8.3 The equivalence principle and binding energy (26E1, 26E2)

**Setup.** A bound B = 2 torus and a single B = 1 knot fall in the same ramped uniform field, Φ = g·x with g = 0.0125.
The ratio of their fall rates is the readout.

- **Lattice predictions.** Each falls at a/g = −2E₂/E. That is a 1.3% (h = 0.2) and 0.6% (h = 0.15) difference
  between them, against 1 in the continuum. If binding energy did not gravitate, the ratio would be 2E₁/E₂ = 1.041–1.043.
- **A non-energy control.** A coupling not tied to energy, run in the same setup, predicts a ratio of 1.39–1.43.

| | h = 0.2 | h = 0.15 |
|---|---:|---:|
| Ratio B2/B1, energy coupling (four readouts) | 0.995–1.020 | **0.988–1.009** |
| Lattice prediction | 1.013 | 1.006 |
| No-binding alternative | 1.041 | 1.043 |
| Control coupling, measured (predicted) | 1.35–1.45 (1.425) | 1.32–1.41 (1.39) |

On the finer grid every readout is 3.4–5.5% below the no-binding value. *Demonstrated (exploratory, two resolutions):*
the bound pair, binding energy included, falls with the single knot. The method does detect a built-in violation: the
control coupling gives one. The binding energy is only 4% of the pair's mass, so this is a weak-field, few-percent test.

![Figure 6](figures/exgc26e2_fall.png)

**Figure 6.** EX-GC26E2 (h = 0.15): fall of the single knot and the bound pair under the energy coupling and the control
coupling.

### 8.4 The knot sources its own field (26C)

**Setup.** The knot starts with Φ = 0 and is evolved with the dynamical field (G_N = 0.01 and 0.02, box ±17, T = 12).

- **The field forms causally and is 1/r.** It grows as a front moving at c. Behind the front r·Φ is constant to 2%
  from r = 3 to 10.
- **Its strength equals the knot's own source.** A/G_N is 0.995 of the integrated ρ. As G_N → 0 it tends to 2E₂ to
  within 0.4%. 2E₂ is the knot's scalar (Nordström) source; its rest energy is E₂ + E₄. The two agree only when the
  Derrick balance E₂ = E₄ holds, which the lattice breaks (E₂/E₄ = 0.88 at h = 0.2, Section 8.1). *(Corrected in
  revision 2: the first draft called 2E₂ the rest energy.)*
- **Active mass of the bound pair.** B2 ÷ B1 is 1.936. The lattice prediction is 1.947, the energy ratio 1.922, and
  no binding would give 2. So binding energy is a weaker source, as 26E found it is a weaker falling mass.
- **Stable.** Total energy (knot plus field) is conserved to 3e-12. The knot keeps its degree and does not move.

![Figure 7](figures/exgc26c_field.png)

**Figure 7.** EX-GC26C: r·Φ normalised to the knot's source (1 = exact 1/r), and the energy exchange between knot and
field.

### 8.5 Coasting with its own field: no drag (26D)

**Setup.** The settled 26C knot and its field were Lorentz-boosted together to u = 0.1 and 0.3 and run to T = 8. Each
run is compared with a no-field control.

- **No drag.** The coupled knot's speed changed exactly as the control's did. The difference was −7e-5 and +5e-6 over
  8 time units; the consumption models of Section 6 lost their speed in about 0.04.
- **The field moves with the knot, contracted along the motion.** From a clean field-only check:
  - fore/aft ratio 1.000–1.013;
  - axial/side ratio 0.949–0.957 at u = 0.3, where 1/γ = 0.954.
- **A setup flaw.** In the PC runs themselves a far-field taper in the setup spoiled the co-motion readout beyond
  distance 3. This is recorded as a plan flaw.
- **Energy** conserved to 5e-10.

The rest-frame obstruction of Section 7.1 is absent, as the design intended.

![Figure 8](figures/exgc26d_drag.png)

**Figure 8.** EX-GC26D: centroid speed of the coupled knot and its no-field control (left), and the fore/aft field ratio
for the PC setup and for the exact far field (right).

### 8.6 Two knots attract (26F)

**Setup.** Two B = 1 knots, each with its own field, start at rest at d = 6 and 9.2 (G_N = 0.01, T = 10). The knots also
repel each other directly through their Skyrme tails, at about 1.5–2 times gravity even in the least-repulsive
orientation. Each run therefore has a G_N = 0 control with the identical start, and the gravitational signal is the
separation difference.

**Prediction.** Newtonian: a_rel = −2(2E₂/E)A/d², using 26C's A and 26E's passive charge.

| d | baryon centroid ÷ prediction | energy centroid ÷ prediction |
|---:|---:|---:|
| 6 | 0.90 | 0.84–0.96 |
| 9.2 | 0.95–0.96 | 0.89–0.92 |

- **The pull is inverse-square.** The ratio of pulls at the two distances is 2.20–2.38. The prediction is 2.35; a 1/d
  force would give 1.53.
- **Registered verdict: supported, narrowly.** The window was 0.90–1.10.
- **The pull is systematically weak.** The likely cause, untested, is that gravity changes the direct Skyrme force,
  which the control cannot remove. That force is larger at d = 6, where the deficit is also larger.
- **Energy** conserved to 2e-10; momentum to 1e-8 of E.

![Figure 9](figures/exgc26f_attraction.png)

**Figure 9.** EX-GC26F: gravitational change in separation (coupled minus control) against the Newtonian prediction
(left), and the raw separations including the direct Skyrme push (right).

### 8.7 What EX-GC26 does and does not show

| Property | Status |
|---|---|
| Stable, lossless topological particle (3D) | Demonstrated (lattice, h = 0.15–0.25) |
| Inertial mass measured independently and equal to rest energy | Demonstrated (0.3% direct; 2–4% force response, shrinking with h) |
| Universal free fall including binding energy | Demonstrated at the few-percent level (two resolutions) |
| Self-generated 1/r field with active mass = energy source | Demonstrated |
| Drag-free coasting with a co-moving, contracted field | Demonstrated |
| Mutual attraction ~1/d² at Newtonian strength | Demonstrated at 0.90–0.96 (one resolution, two separations) |
| Energy coupling derived rather than chosen | No: imposed |
| Light bending, perihelion shift | No: scalar gravity fails these (light bending is obtained at linear order in Section 10) |
| Orbits, strong fields, radiation reaction | Not tested |
| A discrete, causally invariant rule version | Not attempted: continuous fields on a fixed lattice |
| Quantum spin or statistics | No |

*(Interpretation.)* The three lines of this programme (gravity, topology, inertia) do coexist in one conservative,
relativistic field configuration. That was the decisive question posed in v0.3. But the coexistence is guaranteed by the
chosen relativistic action and the von Laue theorem. The runs show that a lattice realisation inherits it to a few
percent. They do not discover gravity: the coupling to energy is put in. Relative to Model Gc, the price is the one
stated in Section 7.4. G is no longer a conserved, consumed carrier. Gravity becomes a field disturbance, not a flow.

Records: `results/EX-GC26A` to `results/EX-GC26F`, each with its note, code (`src/exgc26*.py`), figure and compute
record. The three PC studies (26E2, 26D, 26F) used 12.6 core-hours of the PI's 40 core-hour allowance.

---

## 9. Intermediate explorations: where could a common coupling come from? (EX-GC27–33)

EX-GC26 worked because one action multiplied every matter term by the same factor. That coupling was *imposed*. The
next series asked whether something deeper could supply it. Most of these studies were designed and run by ChatGPT,
with Claude reviewing and reproducing them, and all are closed by the PI. None uses Model G or Gc dynamics. They are
summarised briefly here; each has its own note and review.

- **Vacuum (zero-point) responses (27A/B, 28A–H, 29A).** Independent scale or vacuum terms remove the universality
  guarantee. A non-metric coupling weighs zero-point energy differently from classical energy (0.84 against 0.92 per
  unit). The Casimir interaction of two defects falls as 1/d³, not Newtonian. Loop-induced scalars give
  species-dependent sources unless tuned. Sakharov's induced Einstein–Hilbert term appears with textbook coefficients
  set by the cutoff. With minimal metric coupling the whole dressed particle gravitates (ADM mass), but any extra
  massless scalar is a non-universal fifth force. Reviews: `review/EX-GC27AB_28A_claude_review.md`,
  `review/EX-GC28B-G_claude_review.md`, `review/EX-GC28H_29A_claude_review.md`.
- **Emergent common geometry (30A–B3).** Condensate and Weyl-winding routes either need tuning that fails under
  density or give different metrics to different sectors. Review: `review/EX-GC30A-B3_claude_review.md`.
- **Causal rules and relational vacua (31A–33A).** Exact counterexamples show that a schedule-invariant (causally
  invariant) rule can still carry two different signal speeds, so causal invariance is necessary for the programme's
  goal but does not by itself give one light cone (31A). Archived rewriting rules from a related project showed no two-event causal
  diamonds (31B1), and five hand-built causally invariant rules each had a structural defect (31B1B–F). Positive zero-point link energy favours deleting links, not forming lattices (32C). The
  most useful outcome was 33A: in its coupling framework, a uniform lapse variation shows that the clock part must be
  sourced by the integrated total energy, S = κ(H − E₀). That is an integrated condition. It leaves open the local
  energy and momentum identities a dynamical geometry needs. Review: `review/EX-GC31A-33A_claude_review.md`. The proposed GC33B (IKKT matrix model)
  was not pursued (PI decision, 2026-11-22).

*(Interpretation.)* The series did not find a free origin for the coupling, but it sharpened the question. One
structure must build every field's kinetic term (the matrix-model lesson of GC33A), and its clock part must be sourced
by total energy. EX-GC34 builds such a structure inside our own lattice framework, with the couplings chosen rather
than derived.

---

## 10. One shared lattice structure for every field (EX-GC34)

**Idea.** Every field, matter or light, moves through the same lattice variables, and no field has its own speed
coefficient:
- a **lapse** N per site: the local clock rate, playing the role SQK gives the G concentration;
- **link weights** on the 3 axis and 6 face-diagonal links, whose second moment encodes the full spatial metric
  (A = N√γ γ⁻¹);
- from 34E, a **shift** β per site: how fast the lattice points move relative to the clock-normal observers.

A field's static energy is multiplied by N and its kinetic energy divided by N. That is the "clock rule". Plan:
`docs/EX-GC34_outline.md`. Claude designed and ran all five stages. ChatGPT reviewed them and recomputed parts with
separate analysis code on the committed kernels (2026-11-23); its findings are folded in below. Each stage had a
plan and an `explore/LOG.md` entry pushed before its runs.

### 10.1 One light cone, and textbook bending on prescribed fields (34A, 34A-r)

- **One cone.** Massless, massive, two-component and non-linear sigma-model fields all move at the shared-structure
  prediction, within 0.19% (linear) and 0.32% (sigma model), on flat and anisotropic backgrounds (M1, 54/54). A
  control field with its own link weights is caught at +4.7% to +4.9%.
- **Bending.** In a prescribed weak field, a massless packet bends 2.004 × as much in a GR-like (γ = 1) background as
  in a lapse-only one. A conformally flat (Nordström) background bends it by 0.005 of that (Figure 10a).
- **Record:** 68 of 69 registered cases pass. The miss is the sigma model in the GR-like background, 5.3% against a
  5% tolerance. The first run (34A) failed its registered readout because packet tails wrapped around too small a
  periodic box. That was a plan flaw, and 34A-r reran the study with a wrap-immune circular centroid.
- **What it means.** This is by construction: it verifies the code and the readout. It does not show that matter
  produces such fields. The circular centroid is immune to wrap-around, but a spread or skewed packet can still make
  it differ from a spectral or detector-based direction, and the separate M2 estimators differed by about 20%, which
  limits the precision independently established for that readout (ChatGPT review).

### 10.2 What sources each part (34B)

- **Clock (lapse) part.** For every field built on the structure, the lapse source is the energy density, exactly
  (≤ 1e-6 in all 7 cases). This includes the B = 2 knot's binding energy and moving packets. It follows from the
  chosen matter action L = K/N − NU: the GC33A condition holds by construction. For the knot at rest the code assigns
  the source directly; the moving-packet finite differences are a genuine implementation check. A boosted knot, a
  dynamical free-fall comparison and gravitational self-energy were outside the test.
- **Spatial part.** Its source is the stress tensor. For a knot at rest the stress integrates to the lattice Derrick
  offset only: 6.4% of E at h = 0.2 and 3.6% at h = 0.15, which is the h² scaling, so it goes to zero in the continuum
  (von Laue). Radiation and moving matter do source it.
- **Record:** 5 of 6 registered criteria pass. The massive-packet row failed because of a formula slip in my plan
  (v_g·v_p written for v_g/v_p); the data agree with the correct expectation to 0.75%.
- **Consequence.** The shared structure fixes universal coupling, but not light bending. If each part obeyed its own
  equation, a body at rest would produce only a lapse field (γ = 0, half of GR's bending).

### 10.3 What selects GR's light bending (34C, analytic)

Static, linear, in Fourier space (sympy), with a separate numerical deflection check:

| gravity action | γ |
|---|---:|
| lapse and spatial metric as independent fields | 0 |
| Nordström (conformally flat) | −1 |
| "pure clock" rule only (lapse multiplies gravity's own energy, as for matter) | free (depends on coefficients) |
| pure clock + linear gauge invariance | still free |
| **pure clock + one relabelling-invariant energy (√γR, static Fierz–Pauli = ADM)** | **1** |

*Demonstrated (conditional derivation):* in the static, weak-field, two-derivative model studied, both rules are
needed, and together they give exactly linearised GR's static equations with a Newtonian lapse. The pure-clock rule is
the matter rule of 10.2 applied to gravity itself. The covariance rule is continuum covariance of the chosen functional
N√γR, which is a different requirement from relabelling the points of a graph; what supplies it on a lattice is open.
The numerical ray check reuses the solved spectra, so it checks the deflection readout rather than the derivation.

### 10.4 A lattice-native covariant energy: Regge calculus (34D)

- **Construction.** Each cube is split into 6 tetrahedra (7 edges per vertex). Gravity's energy is
  (1/κ) Σ_edges N_e l_e ε_e, with ε_e the deficit angle around edge e (Regge 1961), multiplied by the lapse as the
  clock rule requires.
- **Static field of a mass.** *Demonstrated:* the solution is exactly linearised GR's isotropic one at every lattice
  wavelength. Each edge shrinks by the mean lapse of its two ends, plus a relabelling of the lattice points, which fits
  to 1e-13 over the whole Brillouin zone (post hoc). The lapse is Newtonian with G = κ/8π, with a 0.02% lattice
  dispersion at kh = 0.05. Implementation checks pass, including a direct non-linear Regge sum (1e-5).
- **Light bending.** A straight-ray readout gives a ratio of exactly 2 for Gaussian and knot sources. That is an
  identity for rays along lattice edge directions.
- **Registered failure.** The packet test (P5) needed both the packet and the ray ratio within 2 ± 3%. The packet
  bent 2.056 × the lapse-only amount, inside the window; the rays bent 2.0615 ×, just outside it, so P5 failed.
  *(Corrected in revision 2: the first draft said both missed.)* On the same geometry written in isotropic
  coordinates (post hoc), they bent 1.989 × and 2.000 ×. That points to a coordinate effect: the direction was
  measured 10–18 units from the mass. It shows the readout depends on the metric representation; a detector-frame
  observable with consistently transformed launch and measurement would establish how much is coordinate. Rays bent
  about 3% more than the packets in both backgrounds, the opposite sign to 34A-r, so P6 (field versus ray) also failed
  in the isotropic rerun. That cause is not traced.
- **Review.** ChatGPT inserted the conformal edge solution directly into the static kernel at six further
  wavevectors, including zone-boundary points: the edge equations cancelled to round-off and the lapse equation matched
  the lattice Poisson symbol. This corroborates the finite-spacing identity for this energy-only kernel.
- **Moving sources (analytic).** Without a shift, a moving mass's gravitomagnetic field has to be stored in the
  spatial metric with amplitude ∝ 1/(k·v), and it is lost for modes with k ⊥ v. So the structure needs a shift.

### 10.5 Adding the shift: gravitomagnetism, and an unstable vacuum branch (34E)

- **Construction.** The shift β is the velocity of the lattice points relative to the clock-normal observers. Each
  tetrahedron's strain rate comes from its 6 edge-length rates minus what the vertex motion explains. The kinetic
  energy is the lattice DeWitt form (1/2κ) Σ V (K_ijK_ij − K²)/N, so the clock rule applies again. Lapse and shift
  have no time derivatives, as in GR. Whether their equations act as GR's two constraints depends on the lattice
  keeping GR's re-slicing symmetry, and it does not (below).
- **Gravitomagnetism.** *Demonstrated:* for a prescribed moving source, the linearised Riemann tensor matches
  linearised GR to 4.2e-4 at kh = 0.05, shrinking as k². For motion perpendicular to the wavevector (34D's failing
  case) the momentum constraint holds to 1e-15. A forced solve like this can succeed even when the vacuum has an
  unstable mode, so it does not test stability.
- **Gravitational waves.** *Demonstrated (post hoc):* two oscillating modes in every direction, moving within
  1.4e-4 of the light speed that matter has on the same lattice at kh = 0.05. Off the lattice axes the two
  polarisations split by 2e-4 (∝ k²), which is lattice anisotropy (Figure 10b). ChatGPT quoted 2.5e-4 for the faster
  face-diagonal branch; we could not reproduce that figure, and the difference is unresolved (both are inside the
  registered 1e-3).
- **A growing vacuum mode.** *Found by ChatGPT's review, confirmed post hoc* (`src/exgc34e_review_unstable.py`): the
  vacuum equations also have a pair of modes with imaginary frequency, so one grows exponentially. Im ω/k is 1.416
  (body diagonal), 1.422 (a generic direction), 2.124 (face diagonal) and 1.574 just off the axis, at kh = 0.05, and
  it does not shrink as the lattice is refined (1.415 → 1.436 for the body diagonal from kh = 0.025 to 0.2; Figure
  10c). Each root satisfies all eleven linear equations to round-off. The mode contains only lapse and lengthwise
  shift: it is the re-slicing direction, about 99.98% a coordinate change at kh = 0.05, with a curvature-carrying part
  of about 0.06 (kh)². Where the re-slicing symmetry is exact this direction is pure gauge; off the axes the lattice
  breaks the symmetry at O((kh)²) and turns it into a growing solution. Along the axes themselves this method cannot
  decide, because the pencil is degenerate there. The roots were already in the committed eigenvalue output; my
  registered code kept only real roots and my post hoc scan searched only real frequencies, so the first draft's claim
  of "exactly two modes and no other" was wrong. Regge-type lattice gravity is known to break this symmetry (Bahr and
  Dittrich 2009); here it shows up already at linear order.
- **Registered failure.** The registered mode-count method failed (it found 0, 1 and 2 modes along 100, 110 and 111),
  because its matrix pencil is singular where the lattice keeps the re-slicing symmetry exactly and nearly singular
  elsewhere.

![Figure 10](figures/wp_gc34_bending_waves.png)

**Figure 10.** (a) Light deflection divided by the lapse-only deflection for a massless packet (blue) and the ray
prediction (orange) on the shared lattice: prescribed Nordström, lapse-only and GR-like fields (34A-r), and the
Regge-solved field of a mass as solved (34D, registered) and in isotropic coordinates (34D, post hoc). (b)
Oscillating gravitational-wave speeds on the lattice (34E, post hoc scan) for three directions, against the light
speed of a massless matter field on the same structure. (c) Growth rate Im ω/k of the unstable re-slicing branch
(34E, post hoc review check) against lattice spacing: it does not go to zero as kh → 0. Generated by `src/whitepaper_figures_v05.py` from committed records. The
34A-r cone figure is `figures/exgc34ar_cone.png`.

### 10.6 From the unstable kinetic action to staggered Y1 (34F–O)

- **34F–H.** The follow-up spectrum and evolution checks confirmed the off-axis instability for the original kinetic construction. Tested fixes and fits did not provide an acceptable replacement. The failure in §10.5 remains part of the record for that action.
- **34I–L.** The exact linear lattice re-slicing identity gave a stricter diagnostic than agreement of eigenfrequencies alone. Moving-source checks exposed an error linear in spacing in the tested unstaggered formulation.
- **34M–O.** On J1 the flat scalar action conserved energy exactly and failed local momentum conservation. Matching the locations and derivative operators of the staggered fields led to Y1. The vacuum calculation and the scalar energy and momentum identities test complementary sides of the linear equation: the geometry requires a conserved source, and the scalar action supplies the matching current. These are finite-spacing results for the tested linear operators and matter sector.

### 10.7 Sourcing, reciprocity and the nonlinear symmetry limit (34P–Z)

- **34P–R.** Propagating scalar sources produced time-dependent tidal curvature in Y1. The kinetic and leading matter-feedback tests took the coupling beyond a static prescribed source. Leading response tests and the fully reciprocal coupled evolution are distinct benchmarks.
- **34S–U.** Direct next-order sourcing exposed a conservation defect. The continuum identity and the homogeneous mode were checked separately. On a periodic domain the uniform scalar energy cannot be discarded as if it were a local constraint correction. The isolated spherical benchmark probes a different boundary-value problem.
- **34V–Z.** The tested discrete corrections did not deliver exact nonlinear compatibility across the independent conservation, symmetry and physical response checks. Training and held-out results in 34Z bound what can be achieved by its chosen operator family and sampled data. They leave other discretizations open.

The PI accepted staggered Y1 as the current approximate reference and ended the search for exact nonlinear corrections in this series. Its exact constraints apply to the linear discretization. At next order the residual, its dependence on spacing and time, and the treatment of the homogeneous mode are part of the result. This distinction matters for interpreting any curvature response as evidence for gravity emerging from microscopic rules.

See [the GC34 equation record](EX-GC34_equations.md), [the independent Q–Z synthesis](../review/EX-GC34Q-Z_claude_review.md), and [the symmetry and formulation note](../docs/EX-GC34_symmetry_and_direction.md).

### 10.8 Reciprocal scalar, knot sources and event scheduling (35A–O)

- **35A and 35C, reciprocal scalar.** The first perturbation to the scalar feeds the second-order metric, closing one perturbative feedback loop. On the compensated periodic packet, the short run passed its registered checks. The subsequent fine run crossed the constraint limit at t=5.75 and reached 0.368 at t=20. Refinement reduced the error at fixed time, and the linear vacuum analysis found no matching exponentially growing mode. The sourced defect still limits the free evolution. The periodic compensator is specific to the benchmark and the homogeneous metric is omitted.
- **35B and 35D, static Skyrme sources.** A finer follow-up recovered both knot profiles. The energy-only source included the degree-two binding deficit in a monopole normalization check and gave leading feedback at rest. The full stress source remained incompatible with static Y1. Tight relaxation and larger boxes made little difference at h=.2. At h=.15 the full residuals fell to 0.867% and 0.698% for B1 and B2, above the 0.1% gate.
- **35E and 35G, projected evolution.** A tensor-weighted affine projection brings the next-order sourced constraints to roundoff at each accepted time and preserves the transverse-traceless components. It applies finite corrections to an imperfect source. At h=.25 the full reconstructed metric contribution to the tidal tensor was 8.94% from its continuum comparator at t=20. At h=.125, the t=20 error was 2.25% and the sampled peak was 2.29%, above the original 2% gate. The [benchmark recipe](../docs/EX-GC35_projected_Y1_recipe.md) records correction norms, the unprojected comparison, and the curvature convention.
- **35F, local schedules.** A one-way linear Y1 scalar-and-metric stencil was implemented as a versioned local dependency graph. All 48 tested legal schedules produced bitwise-identical fields with no barrier between depths. A stale-read control was schedule-dependent. The common-slice constraint error decreased at second order in the two timestep tests. The graph has prescribed dependencies, immutable inputs and a single writer per version. The result applies to that scheduling construction.
- **35H, native Skyrme stress.** Staggered placement reduced the h=.2 full-source residual to 0.962% and 0.679%. The free-scalar Ward identity leaves a reaction term when applied to a hard unit-vector constraint. A periodic rank-one static counterexample isolates that term. The knot test did not meet the exact compatibility gate.
- **35I, prescribed local clock rates.** A lapse step generated a 1.5 ratio in event counts over equal coordinate intervals. At h=.1 the proper-frequency ratio was 0.6671 and the transmitted wave-normal angle was 32.85°, against continuum predictions of 0.6667 and 32.79°. All 18 tested schedules matched their fixed-version reference. The lapse was prescribed and the test used one transverse wave sector.
- **35J, soft constraint.** Replacing the hard unit-vector constraint by a quartic radial site potential removed the multiplier and introduced a different link chain-rule defect. The quadratic control passed at roundoff. The proposed direct soft coupling failed before knot relaxation.
- **35K, static mass-sourced clocks.** A static Gaussian density supplied a Y1 lapse and spatial metric for an equatorial wave packet. With quadratic time reconstruction across unlike clocks, the finest group-direction bends were 3.135° for the full metric and 1.560° for lapse alone. The matched finite-path prediction was 2.834° for the full metric. The ratio near two and the remaining absolute-angle error describe different aspects of the test.

- **35L, competing carrier events.** Final ledgers and firing counts agreed in all 494 configurations. The labelled token-producer and FIFO site-history graph comparisons both had counterexamples. A separate review reproduced the counts and found failures after removing site labels. Agreement of terminal counts is weaker than agreement of causal histories.
- **35M, local constraint damping.** A trace correction and momentum-adjoint correction reduced the h=.25 scalar residual from 0.368 to 0.0449 at t=20, above the accuracy gate. The fixed full-stress knots generated residuals of 0.184 and 0.149. Energy-only controls stayed at roundoff. This qualifies the diagnosis for the tested source and damping, with other formulations open.
- **35N, lens refinement.** The full-to-lapse bending ratio was 2.007 at h=.08, against 2.009 at h=.12. The full-angle discrepancy after leading dispersion correction stayed about 4.4%. The comparison uses a finite wave beam and a straight-ray comparator. The source of the remaining gap is unresolved.
- **35O, reciprocal event clocks.** Packet and carrier counts sourced a retarded lapse in a one-dimensional reduction using Y1's static lapse symbol. The lapse set future event intervals. All 16 tested field schedules gave identical histories under fixed version dependencies. Competing token branches ended with identical fields and carrier counts and inequivalent dependency graphs. Full dynamical tensor Y1 and causal invariance under contested inputs remain open.

### 10.9 Contested events on hypergraphs (35P–X, ChatGPT)

A ChatGPT series tested whether competing rewrite matches, rather than a fixed dependency graph, can be made
order-independent.
- Only independent hops (35P) and non-overlapping one-species exclusion (35Q) passed both graph-equivalence tests.
  Pass-through and absorber rules failed in larger contexts despite passing local examples.
- Output-anchored border rules on strings passed and input-anchored ones did not (35R, 35U). Transport restored the
  plain-graph failure.
- Exclusion rates were reproducible on common cuts, but a density step showed disagreement between foliation and
  probe speed (35S).
- A persistent vertex passed with independent consumed relations; a shared counter reintroduced graph failures (35T).
- No typed binary hypergraph with a shared-edge fork found a bounded anchored join (35V). Recoil changed absorption
  eligibility (35W), and a tick-gated probe did not follow the fixed-site rate (35X).

Causal invariance under contested inputs therefore remains open. Section 11 took the event picture in a different
direction: fixed local events whose *rates* carry the geometry.

## 11. Gravity as event counting, pair forces and internal stress (EX-GC36–83)

From EX-GC36 the programme turned from building a geometry to looking for a *mechanism*: a rule on a discrete substrate from which the weak-field metric follows, rather than one that is assumed. The working hypothesis was one that 35I/35O had suggested. Clocks are events, the lapse N is an event rate, and propagation is carried by coincidences of events. Each step below asks what that hypothesis gives and where it fails. All results are exploratory.

### 11.1 Rewriting rules first (36A–C): no usable particle

CRR's catalogue of 80 closed-particle Wolfram-type rules was audited for the property a causal-invariance argument needs: an order-free, persistent particle whose competing update branches rejoin.
- 36A could not show non-invariance for Rule 55744 because its calibration gate was not met. The result is bounded and descriptive.
- 36B repaired the test so that it finds known delayed joins. Only Rule 66427 keeps its particle once the vertex-order condition is removed, and no CRR particle's branches reconverge.
- 36C showed that 66427's order-free particle does not persist in its own debris.

The catalogue was closed as exhausted for this purpose.

### 11.2 Clocks are one-site events, signals are two-site coincidences (37–41)

**37B is the base of everything after it.** Sites fire at a local rate N. A clock needs one site to fire. A signal needs two neighbouring sites to fire together, so it moves at N². That alone gives light deflection with GR's factor 2:
- tokens slow as N^1.99;
- the Shapiro ratio is 2.00–2.08, and the wave bending ratio relative to a one-site signal is 2.04;
- the absolute angle exceeded the GR target (4GM/b) by 9.6% at the finest spacing tested, against a registered 5%:
  P2 failed, and 35K traced a similar excess to stencil dispersion;
- no Einstein equation and no separately assigned spatial metric are used, but a lapse profile and a lattice
  substrate are supplied.

A conserved carrier gives the 1/r field, with GM set by consumption (Gauss's law, as in EX008). *Imposed:* the counting rule itself and the lapse field. *Not explained:* why coincidence, and the second-order (PPN β) term.

Follow-ups tested what the lapse field must be:
- **37C.** A diffusing carrier has a preferred frame (wake and drag). A wave field with speed 1 does not. So N must be a relativistic wave field.
- **37D.** Per-event random coincidences on a wave pump energy. The coherent wave must be a coarse-grained mode.
- **37A, induced gravity on Y1.** Integrating out a matter field gives a spin-2 stiffness of the right sign, but with c_g ≈ 0.6–0.8, polarisations 2.7× apart and a large mass term. A Lorentz-symmetric cutoff (Pauli–Villars) restores c_g = 1.
- **40B and 41.** The counting rule works on a random network with no lattice and no lengths. The delay comparison transfers. The bending readout through shortest paths on a random graph was inconclusive (too jagged to measure), and sharing site clocks changed the two-site delay by about 16%.

### 11.3 Entanglement as the stiffness or the clock (38–40)

Prompted by Jacobson's entanglement-equilibrium argument:
- **38A.** On Y1, a lattice scalar's entanglement entropy per area and the induced 1/4G agree only partly ("half yes").
- **38B.** The lattice Bisognano–Wichmann relation holds almost exactly (the modular coefficient 2π(j − ½) to 0.02–1.4%). The Tolman response to a lapse has the right sign and shape but about 60% of the size.
- **39A.** Entanglement equilibrium gives a Newton-like G that is roughly block-size independent, but its sign depends on how "fixed volume" is defined on the lattice: the registered rule gives G ≈ +230 to +300, a scale-based rule about −9.
- **40A.** On a pair network, counting fixes the geometry (area) side but not a constant G on the matter side.
- **40C.** A shared-entanglement hub lowers the ground-state energy, traps bound states and two hubs attract, but every influence decays exponentially, faster than the background's own correlations, with no 1/r tail.

*Interpretation:* entanglement reproduces pieces of the structure (area law, modular temperature) but did not supply the coupling, for two explicit reasons: the inferred G depended on a lattice volume convention (39A), and the entanglement defect's influence was short-ranged (40C). The endpoint coincidence rate used later (Section 11.7) is therefore a proposed event rule; its microscopic origin, entanglement or otherwise, is open.

### 11.4 What the lapse couples to (39B–47)

- **39B.** A lapse can shape and even bind matter consistently, but only matter "built like light" responds correctly.
- **39C.** A freely propagating lapse field radiates 1/6 of GR's power from an orbiting pair, so N cannot be a free field with full coupling.
- **42–45** (pair networks with an energy-sourced lapse):
  - a universal 1/r appears only after the vacuum's own energy is subtracted by hand (42);
  - under one consistent energy functional, gravitational mass is neither energy nor universal (43);
  - separating the clock from space fixes the equivalence-principle failure and isolates a spatial link factor (44);
  - heavy matter can be made dust-like, but its binding energy does not gravitate as energy (45, 46).
- **47.** Two bound heavy pairs attract through the prescribed fields with exactly the predicted coefficient. But they accelerate at only about 1.2 × 10⁻⁴ of the Newtonian rate, because a pair's inertia is not tied to its energy. 47R confirmed this.

The matter model was the problem.

### 11.5 Relativistic matter and a coincidence-carried field (48–51)

- **48.** A Wilson–Dirac lattice fermion behaves as relativistic dust: inertia equals E/c² up to mass/cutoff, and stress vanishes at rest and grows as v² when moving. A composite bound by an on-site contact is not relativistic, because the binding has to be carried by a field with its own momentum and stress.
- **49.** If firing-rate changes are passed on by the same two-site coincidences as light, the transported quantity matters:
  - transporting N gives PPN β = −½, which would make Mercury's perihelion advance 1.5 times GR's and is ruled out;
  - transporting the coordinate slowness 1/N², the refractive index light sees in 37B, gives ln N harmonic, the exponential metric and, analytically, β = 1.
- **50.** The vacuum subtraction has a natural reason on the clock side: a uniform lapse is only a change of time unit, so the vacuum lapse response has no mass term. There is no such reason on the spatial side.
- **51.** One declared model end to end (Dirac matter, a coincidence-carried slowness field, light). Its observables are separate:
  - the static field recovered the assigned coupling: effective over input G = 0.99997–1.00000;
  - field and light arrival slopes agreed to 0.1%, but the absolute field speed on that estimator was 1.078 against 1.00 ± 0.02 (FAIL);
  - falling probes accelerated at 0.77–0.86 of the registered comparator (FAIL; the comparator omitted a velocity term and the probe sizes differed);
  - the extracted β was about 1.06 as registered and about 1.00 after a post hoc charge normalisation;
  - momentum balance (action and reaction) held to 1.4%.

### 11.6 Moving matter needs a shift, and the shift can be local events (52–61)

- **52.** The 51 model has a preferred frame for moving matter. Two bodies moving side by side at V = 0.2 give R_dyn = 1.115, 11.5% above the co-moving point-body comparator, and α₁ ≈ −8 in PPN terms. A single scalar cannot carry gravity's "magnetic" part, g₀ᵢ.
- **53.** A signed timing offset on each link (the shift β = g₀ᵢ), sourced by matter momentum P with ∇²β = λκ j and *imposed* λ = 4, brings the ratio to R = 0.9975 at V = 0.2 and one depth (65 later found a depth dependence). Linear interpolation through λ = 0, 2 and 4 put the Lorentz-invariant value at λ* ≈ 3.91 at that depth.
- **54.** "Doppler-squared" counting (a two-site count shifted at both endpoints by (1 ∓ v), giving 2 × 2 = 4) supplies the strength without a fit. With the energy current as the counted operator, R = 1.019. The shortfall was traced to the clock-rate weights inside the operator. 54A showed that a directed offset built from the N history alone is a gradient, so the source must read matter directly.
- **55, 56.** Of the rules tested, only the momentum rule P, used both to source and to feel the shift, gives one energy-conserving interaction with R near 1 (0.9986 at one speed and depth). −β·P is exactly a real directed amplitude transfer and carries every Dirac packet with the same drift as light. A clock reads the shift exactly once its pulse is prepared in the locally synchronised frame.
- **57, 58.** Frame dragging read by light, by an orbiting packet and by spin agrees with the lattice curl to 0.5%. Canonical P misses GR's spin term. Plaquette (circulation) events add the Belinfante ¼Cᵀs term. The PS rule is order-free to (β dt)², and spin sources J = L + S.
- **59, 60.** Notation: the site spin density s is the Dirac spin expectation per site; the link momentum P is Im ψ_x†ψ_{x+a}; the PS source is P plus the Belinfante term ¼Cᵀs, where C is the lattice curl. Figure 11 shows the packet.
  - **59.** A resting polarised packet's PS source, solved statically with a zero boundary, precessed a second packet's spin at 0.977–0.987 of the free-space weak-field rate on axis. The equatorial result failed (0.775).
  - **60.** The equatorial miss was a readout convention: the raw spin Σ read at equal coordinate time responds to the shear of β (coefficient 0.093), while total J is nearly shear-blind (0.002). The frozen calibration predicted a new site to 0.02%.

![Figure 11. The EX-GC59 source packet: a resting, spin-polarised lattice Dirac packet, its link momentum P and the PS source that feeds the shift.](figures/GC59-source-packet-annotated.png)
- **61.** The static Poisson solve was replaced by a local, order-free event rule: half-drift, a two-link coincidence kick, half-drift.
  - It matches the wave law to 8 × 10⁻⁵, settles to the free-space field and is causal. The flat-weight wave law and the spin coupling are supplied; order independence holds within a drift or kick class, and the classes follow a prescribed sequence.
  - This is a one-way experiment: a prescribed spinning source feeds the shift, and the source neither recoils nor exchanges spin with the probe. Before reflections arrive, at 16 sites on axis, the probe's spin precession rate was 1.0012 times the source-based free-space weak-field prediction, and total J gave 1.0072.
  - The timing slopes were 0.89 and 0.83 against 1.00 (FAIL), and the tilted off-axis total-J prediction missed by 41% (FAIL).
  - 59's 2% deficit was the zero-boundary static solve.
  - Switching on the prescribed spin produced a shift transient that later reflected from the boundary. It reflects a source that does not conserve angular momentum; it is not a measurement of gravitational radiation or its multipole content.

### 11.7 What λ = 4 counts (62–69)

**62, paper only.** In linearised GR in D > 2 space dimensions, λ = 2(1 + γ) = 2(D − 1)/(D − 2) (the clock-normalised formula; its denominator vanishes at D = 2). This is exactly the no-preferred-frame condition α₁ = 0, and it follows from boosting a static field: h₀ₓ = v(h₀₀ + hₓₓ). It is a continuum target conditional on Lorentz covariance; the link experiment has not derived that covariance, or the integer 4, from event counts.
- So the "4" splits into two parts. 1 + γ = 2 is 37B's two-site count (3D only). The factor 2 is the boost mixing t and x in the symmetric metric.
- In counting language, the shift is the forward-minus-backward asymmetry of the signal count, with both endpoints Doppler-shifted. That is 54's rule; an earlier draft of the note mischaracterised 54 and was corrected the same day.
- In ruler units the 3D couplings are clock 1, light 2 and shift 4, which matches the number of plaquettes sharing a link. That is a reading, not a theorem.

**63, 64: the count per local tick.** Counting the directed signals in the endpoints' own ticks (the energy current with flat weights) gives R = 1.0028 at V = 0.2 with nothing tuned, against 54's 1.019. The offset from the momentum rule transfers:
- +0.0054 to +0.0064 at three well depths, two widths and both boost directions;
- the offset is depth-independent, scales as V², and is unchanged at half the time step.

But the count carries no spin term: a resting polarised packet's counted source has 9.2% of the PS moment, all of it orbital. Used reciprocally, both to source and to feel the shift, the count is consistent but weaker (R = 1.0093, an estimated λ_eff ≈ 3.71). Codex's review notes that 3.71 is an extrapolation from the initial strength, not a measured sweep.

**65: two diagnostics.**
- The hybrid source (the counted orbital current plus ¼Cᵀs) has 0.993 of the PS source's dipole. Its in-plane precession, compared with PS's (the hybrid/PS ratio of two precession rates), is low because of its near-field shape, not the detector: 60's frozen calibration predicts that ratio to 3 × 10⁻⁴, and total J shows the same deficit. The 3 × 10⁻⁴ is the precision of a ratio, not of either detector's absolute rate.
- The momentum rule's R depends on well depth: 1.0031, 0.9986 and 0.9897 at κ₀/2, κ₀ and 2κ₀. Enlarging the box changes that slope by only 1.8%. So λ* = 3.91 belongs to one depth and mixes a linear and a nonlinear error.

**66: the coincidence rate and the depth trend.** Weighting the momentum source (only the source; the coupling stays canonical) by the two-site coincidence rate W = N_xN_{x+a}, the same rule that gives light its factor 2, with nothing tuned, flattens R across a factor 4 in depth: 1.0078, 1.0079 and 1.0081, clustered near 1.008 rather than 1.
- The exponent that zeroes the depth slope is about 1.9 with the full fit and 1.6 with t ≥ 2. Codex's review: a 37-fold or 4.5-fold reduction depending on the fit window, which favours the endpoint weighting without pinning the exponent at exactly 2.
- At linear order the remaining offset corresponds to a compensating multiplier λ* ≈ 4.26, extrapolated from this finite-lattice pair observable. The initial-strength predictor failed for N-weighted sources (P3).
- The reciprocal version (weight on both source and coupling) overshoots. So the depth-flat rule is not yet one interaction, and its energy balance in an evolving well was not measured.

**67: is 4.26 the coupling or the lattice?** The pair ratio mixes shift, scalar field, lattice matter dispersion and force readout, so a fitted λ can compensate an error in any of them. EX-GC67 froze 4.26 and tested it out of sample, then refined the lattice.
- At a new depth (κ₀/3), the frozen value predicts all three pairs: R = 1.0004 for the coincidence-rate rule at λ = 4.26, and 1.0047 and 0.9972 for the plain rule at λ = 4 and 4.26. All are within a few 10⁻⁴ of the predictions.
- On a lattice 2/3 as fine, with the physical setup fixed, the plain rule's R (λ = 4) and the scalar-only R (λ = 0) both rose by about 0.001, the same to 0.00017. So the *change between the two grids* is shared by matter, scalar field or readout; this does not locate the offset common to both grids. The depth-corrected plain-rule offset did not shrink to the 0.44 an O(a²) effect would give (1.14, using the coarse grid's depth correction on both). The weighted rule at 4.26 was not run on the fine grid, so its fine-grid calibration is unmeasured.
- At V = 0.3 the plain rule gave 1.0027 against 1.0070 ± 0.003 (registered FAIL; a t ≥ 2 fit would pass) and the weighted rule 0.9969 against 1.000 ± 0.004. With the same fit window at both speeds, the plain rule departs from leading V² scaling by −0.0044 (full window) or −0.0041 (t ≥ 2). Codex's review notes that two speeds cannot identify the higher-order term or its origin.

In Codex's wording: at a held-out well depth and speed 0.2, the endpoint-weighted momentum source with frozen multiplier 4.26 gave a normalized force ratio of 1.00044. A higher-speed test gave mixed results. Refining the lattice changed the unweighted and scalar-only ratios by similar amounts; the refined-grid value of the weighted-source calibration remains unmeasured. 4.26 is therefore a calibration of this finite-lattice pair experiment, not a measured property of the coupling.

**68: the calibration on the finer lattice, and its speed dependence.** At half reference depth and nominal speed 0.2, the endpoint-weighted source with multiplier 4.26 gave normalized pair forces of 1.00050 and 1.00156 on two matched lattices, with the same λ-slope to 0.1%. The inferred multiplier depends on packet normalization (the packets move 13% slower than nominal; normalising by their energy ratio moves the root from 4.28 to 4.14) and on speed (4.36, 4.28 and 4.22 at V = 0.1, 0.2 and 0.3), and the two highest-speed scaling predictions failed. With the shift off, the high-speed departure from V² scaling is +0.029; turning it on at λ = 4 brings it to −0.002, a large cancellation. One frozen multiplier, 4.26, gives R = 1.00067, 1.00050 and 0.99691 at the three speeds, a largest error of 0.31%. The pair measurement therefore calibrates this setup without fixing a universal shift coupling.

**69: where the compensating multiplier comes from.** A static number computed at t = 0, the shift charge over the lapse charge of the same packet (scaled by the continuum q = E(1 + v²)), predicts the pair's λ* across speed: 4.34, 4.28 and 4.21 against 4.36, 4.28 and 4.22. It is less exact on the finer lattice and for a boosted packet (within 0.06). The reason is that the lapse charge q = ∂H/∂N exceeds the energy even at rest (1.135 E), because the coincidence weights count hopping energy twice, while the momentum source is close to energy × velocity. GR's λ = 4 presupposes that the two sources are the same body's energy and momentum. The static correlation motivated a direct calculation of the extended-pair observable (Section 11.8). The registered force-normalisation predictions all failed: an approximate boosted preparation gave R = 1.0107, and the pair ratio depends on packet width (λ* = 4.48, 4.28 and 4.10 at σ = 4, 5 and 6.5).

### 11.8 Free packets and the meaning of a fitted coupling (GC70–74)

A Dirac packet at rest has zero mean momentum but a spread of Fourier momenta. Its internal stress, spreading rate and energy-center speed can all affect the transverse force measured over a finite time. In the packet studies F₁ is the linear coefficient in a quadratic fit to transverse momentum after subtracting the single-packet control. The crossing λ* is inferred from two or more force measurements. [Annotated packet and measurement definitions](figures/GC59-source-packet-annotated.pdf)

GC70 put the shift interaction into one reciprocal energy term. In a nonuniform well the energy drift was 21 times smaller than for the nonreciprocal coincidence-weighted source. The reciprocal variant still missed its depth and crossing predictions (λ* = 4.32). At fixed initial width, GC71 found nominal crossings of 4.646, 4.055 and 3.945 as the rest-mass parameter increased from 0.45 to 0.8 and 1.0. Two of four predictions passed. GC72 bracketed the previously extrapolated nominal crossings and tested a lower-stress preparation with its measured speed. At mass 1.2 the force ratio crossed unity at 3.816, against 3.81 ± 0.06; all four gates passed. The 3.77 zero-stress intercept required an extrapolation and an interpolated slope for the intermediate fine-grid mass. [GC70](../results/EX-GC70/) · [GC71](../results/EX-GC71/) · [GC72](../results/EX-GC72/)

GC73 compared the trajectories with two linear, quasi-static calculations of the extended-pair force. The continuum version gave 0.99327 at λ = 4 for the low-stress packet, compared with the measured 0.99225 using each preparation’s energy-center speed. The lattice version missed its validation tolerance (0.00180 against 0.0015 on the nominal ratio). Its rest and moving forces were each about 9% high; their common error largely cancelled in the ratio. GC74’s four registered predictions failed. In a subsequent box-size check, the weak-field rest-force discrepancy against free space fell from 6.6% to 1.6% as the grid grew from 49 to 97 sites per side. The packet series gives a reason to retain λ = 4 as a reference. An independent general-relativistic force prediction for the same extended source and probe remains open. [GC73](../results/EX-GC73/) · [GC73 review](../review/EX-GC73_codex_review.md) · [GC74](../results/EX-GC74/)

### 11.9 Moving reference knots and the two limits (GC75–81)

GC75 replaced free packets with individually bound Skyrme knots in the counting model’s lapse and shift. For an isolated resting knot, Q/E was 1.0640 and 1.0362 at spacings 0.20 and 0.15. A source-balance estimate suggested a crossing near 4 on refinement. Actual pair forces required a control because the two knot fields also interact directly. GC76’s full-window estimator followed breathing in the newly prepared wells and failed every prediction. In GC77 the field-on and field-off pairs relaxed separately, leaving different matter configurations at subtraction. The coarse-grid force ratio was 0.750; the fine-grid value of 0.992 could not validate the subtraction. [GC75](../results/EX-GC75/) · [GC76](../results/EX-GC76/) · [GC77](../results/EX-GC77/)

GC78 evaluated the initial derivative of the lower half-box momentum twice on identical matter and velocity arrays. Subtracting the flat-field derivative isolates the change produced by switching on the fields. In all six preparations the total initial force still pointed outward; the fields reduced the repulsion. GC79 then fixed the center spacing and midplane convention across four resolutions. A single-body control was at most 0.00039 of the pair signal. At rest the companion-induced contribution fell as distance to the power −1.997 over separations 8.0–11.2, with amplitude about 94% of the Newtonian reference on that scan. The near-unity value at h = 0.15 in GC78 proved to be a crossing as spacing decreased. [GC78](../results/EX-GC78/) · [GC79](../results/EX-GC79/)

For speed u = 0.2 transverse to the separation, let F denote that instantaneous field-induced force. The measured quantity is R₀ = F(moving)/[F(rest)√(1−u²)]. GC79 extrapolated R₀(4) to 0.99439 at fixed G = 0.01. GC80 tightened the isolated knots and obtained 0.99498. Increasing the field-box size changed the ratio by −0.00008 in the tested case. Halving G instead raised it by 0.00329 at h = 0.15, well beyond the 0.0005 tolerance. Thus removing a spatial discretization and weakening the fields answer different questions. [GC79 review](../review/EX-GC79_codex_review.md) · [GC80](../results/EX-GC80/)

GC81 froze a prediction at a third, weaker field before running it and crossed field strength with resolution. The table gives the measured R₀(4) for the tightened knots at separation 9.6.

| Spacing h | G = 0.010 | G = 0.005 | G = 0.0025 |
|---:|---:|---:|---:|
| 0.20 | 1.00365 | 1.00693 | 1.00866 |
| 0.15 | 0.99972 | 1.00301 | 1.00474 |
| 0.12 | 0.99808 | 1.00137 | 1.00310 |
| 0.10 | 0.99721 | 1.00051 | 1.00223 |

The frozen forecast at h = 0.15 in the matched forecast box was 1.004659 ± 0.0005; the measurement was 1.004740. Fitting R₀ = R₀₀ + a h² + b G + c G h² gives R₀₀(4) = 1.001656. The corresponding λ*₀₀ = 4.039 is a short extrapolation from λ = 3 and 4. All six registered predictions passed. The fitted b ≈ −0.668 accounts for the earlier fixed-G shortfall. Dropping either end of the spacing series or allowing curvature leaves the intercept inside the registered ±0.003 band. This tests one instantaneous observable, at one speed and orientation, in reference matter. The model supplies λ. Separating the scalar field, rest normalization and shift contributions to the G slope would require an independent measurement. [GC81 records](../results/EX-GC81/) · [Independent scoring and fit sensitivities](../review/EX-GC81_codex_review.md)

### 11.10 How stress enters the source and how a knot moves it (GC82–83)

The counting prescription assigns a local tick rate N and a spatial slowness 1/N. The variational rule takes the lapse source to be q = ∂H/∂N at fixed canonical momentum. At flat lapse and zero shift the resulting kernel gives q = 4k₂ + 2k₄ + 2e₄, where k and e denote local kinetic and gradient energy terms and the subscripts denote their derivative order. At rest, integration gives **E = E₂ + E₄**, **Q = 2E₄**, and hence **Q − E = E₄ − E₂**. In the continuum a uniform change of size by a factor s changes the static energy to sE₂ + E₄/s. At a stationary size the two terms balance. The total energy remains positive even when the integrated stress vanishes. This source uses a different lapse coupling from the Nordström construction in Section 8.4. [Kernel and weights](../src/exgc75_stencil.cpp) · [GC82 assumptions and derivation](../spec/EX-GC82_plan.md)

GC82 prepared one compressed and one stretched knot with matched energy. At h = 0.2 their Q/E values were 1.16286 and 0.95259. The energy difference was less than one part in 100 million. The charge contrast of 21% verifies the implementation of the prescribed source response. After release, the matter evolved in flat space. Over t = 4–12 the mean core-charge contrast was −0.081 of the initial whole-knot contrast. This is a signed average over roughly one breathing cycle. The dilation-identity gate failed, and static tails contaminated the radiation readout. The uncorrected exterior charge also missed its gate; a subsequent point-source calibration reproduced the effect of the fixed walls. Neither long-time cancellation nor a radiative charge-to-energy ratio of two was established. [GC82 results](../results/EX-GC82/) · [GC82 review](../review/EX-GC82_codex_review.md)

![Measured knot-pair force ratios versus squared lattice spacing at three field strengths, and core charge divided by core energy versus time for three single-knot preparations.](figures/wp_gc81_gc82_knot_observables.png)

**Figure 12.** Left: GC81 at λ = 4; points are finite-spacing measurements and lines connect runs at fixed G. The dashed line marks the point-body benchmark. Right: GC82 at h = 0.2. The core is the fixed sphere r < 4 in lattice units. Shading marks the registered averaging window. Both stressed cores oscillate around the relaxed control, whose charge itself exceeds its energy on this grid. [GC81 force grid](../results/EX-GC81/summary.json) · [GC82 trajectories](../results/EX-GC82/)

GC83 directly summed momentum transfer across lattice faces bounding the core. For a fixed region V the discrete accounting is

$$
Q_V-E_V = \dot{D}_V + B_V-K_V-F_V.
$$

Here D is the spatial moment of momentum, B the outward face contribution, K the face-to-site trace correction and F the moment of the residual between the measured momentum derivative and the divergence of the chosen stress tensor. Over the first two time units of the stretched run, the change in the GC82 residual was +0.026291E. The change in −F supplied +0.020697E and the effective boundary term supplied +0.005722E. Wall-site conventions and numerical differentiation account for the remaining difference. The relaxed control failed its stationarity gate after transfer to the run box. The residual decreased at finer spacing for the two stressed states; two spacings do not determine its limiting power. Closure after including F checks the numerical accounting because F itself contains the measured momentum derivative. The unresolved physical test is whether the **raw** excess mean core stress tends toward the relaxed value across later windows. [Corrected GC83 result](../results/EX-GC83/EX-GC83_note.md) · [Matched-aperture calculation](../review/EX-GC83_codex_review.md)

### 11.11 Scope of the original event-counting benchmarks

*Demonstrated (exploratory, on the lattice):*
- With a supplied lapse, one counting rule (one-site clocks at rate N, two-site signals at rate N_xN_y) gives a bending ratio of 2.04 relative to a one-site signal; the absolute angle was 9.6% high (37B). The 1/N² transport rule gives β = 1 analytically (49). With Dirac matter, the static field recovers its input G and field and light share relative arrival slopes; the absolute field speed and probe fall failed (51).
- A shift sourced by matter momentum brings the co-moving pair ratio from 1.115 to near unity at one speed and depth (53, 55). In a one-way, pre-reflection test on axis, local order-free shift events carry spin precession within about 1% of the weak-field rate (61); timing and an off-axis J prediction failed.
- Weighting the momentum source by the same two-site coincidence rate reduced the pair ratio's depth trend 4.5- to 37-fold depending on the fit window (66). A compensating multiplier near 4.26 then calibrates this experiment, with speed and normalisation dependence (67, 68).

*Imposed:*
- the lapse and shift fields and their wave laws;
- the multiplier λ = 4;
- the spin term ¼Cᵀs;
- the Doppler-square argument for the shift's factor 2.

*Not shown:*
- why coincidences, or why the multiplier is 4;
- a reciprocal interaction that passes both the energy and depth benchmarks (GC70);
- any of this at strong field;
- a discrete event-level tally that produces the weights;
- the dimension dependence (D > 2, D ≠ 3) predicted in 62;
- a link back to Model Gc's consumed carrier beyond 37B's Gauss-law source.

---

## 12. The counted vacuum as the source of gravity's dynamics (EX-GC84–121)

Up to GC83 the lapse's field equation, and the gravity actions of Section 10, were *imposed*. From GC85 the question
changed: does the counted matter's own vacuum supply them? This is Sakharov's induced gravity, asked on the lattice.
In this section "counted" means matter weighted by the counting rule of Section 11 (Section 12.3 gives the final
form). The vacuum's response to a prescribed metric perturbation is computed. No gravity action is put in. The toy
model that results was named the **Counted-Vacuum Model (CVM)**; it is our construction. All results are exploratory
and in lattice units.

GC84 first closed the stress question of Section 11.10. Stage A, at h = 0.2, ran 15.7 core-h against a 12 core-h cap.
In the second window (t = 8–16), the squeezed and stretched knots' mean core stress excess, relative to the relaxed
control, was +0.038 and −0.031 of its starting value, inside the ±0.20 band. The run cannot separate radiation from
averaging over undamped breathing. [Codex review: by t = 10 the absorber had taken only 8.5–21.5% of the excess
energy.]

### 12.1 The vacuum stiffens the lapse with the attractive sign (85–90)

- **A scalar (85).** The zero-point energy of a counted lattice scalar gives the lapse N a positive gradient stiffness
  K = 0.0286 per unit k̂² (massless). With matter energy +q δN, minimising gives K∇²δN = q, so 1 − N = Q/(4πK r) and
  G_ind = 1/(4πK). The same vacuum also gives a tadpole and a uniform mass term about 84 times K. Without a
  subtraction there is no Newtonian pole: this is the cosmological-constant problem in the lapse sector.
- **One stated subtraction (86).** Local normal ordering (LNO) counts each site's zero-point energy against a uniform
  substrate at that site's own rate. It removes the uniform terms by construction and leaves a smooth long-wave
  response. A localised source then gives the periodic lattice Poisson field to 1–2%, sourced by T⁰⁰ + Tⁱⁱ (q/E = 1
  at rest, 2 for massless quanta). LNO is chosen, not derived. [Codex review: the comparison is with the periodic
  Poisson field, not the isolated 1/r.]
- **Fermions (87–89).** A counted Wilson–Dirac fermion adds stiffness of the same sign, about 13 times a scalar's
  (87). Moving the Wilson weight from sites to links keeps the sign and multiplies K by 5–6 (88). A regulator that
  couples to curvature differently reverses it: the minimally coupled componentwise regulator gives K_f ≈ −1.85,
  an unstable uniform lapse, while the Lichnerowicz form gives +2.66 (89). So the sign of induced G depends on how the
  regulator meets curvature, the lattice form of Sakharov's ξR problem.
- **No regulator at all (90).** A counted Dirac–Kähler (DK) field on cochains, d + d†, squares exactly to the lattice
  Laplacian, so no Wilson term is needed. It gives K_DK = +4.86, all axial modes positive, and a conditional
  G = 0.0161 (lattice units, three scalars plus one DK field). Arithmetic instead of geometric cell rates halves K;
  the sign survives.

### 12.2 Forces between sources, forecast from the vacuum kernel (91–96)

- **Planar defects (91–92).** GC91's registered test mostly failed: the defect charges are strongly nonlinear in
  strength, and its linear extrapolation missed by 55% (exact weak limit Q/δm = −5.55906, Codex). The force was
  attractive at every separation. GC92 repeated the test prospectively with charges calibrated at the strengths used.
  With no fit, the empty-sea kernel predicted the N-mediated energy to 0.70% and the force to 0.75%, and the miss
  shrank in proportion to strength.
- **Point and smoothed sources in 3D (93–94).** The 3D forecast (one empty-sea response column plus each point
  source's charge) predicts exact minimised energies and forces to 1.7%. But like point defects *repel* along the
  cube axis and body diagonal and attract along the face diagonal. The cause is a sign-alternating charge pattern over
  the defect's own cell (|Q|/Σ|q| ≈ 2%). Smoothed sources (σ ≥ 0.75) are attractive on every ray at every step. No
  monopole window was found at L ≤ 32, and an ideal lattice monopole scored the same way also fails below L = 64.
- **Two bound knots (95).** Two rest Skyrme knots on the DK-coupled lattice attract in all 12 scored pairs. The force
  falls as d^−2.007 over d = 6–20, and the axis and face-diagonal forces agree to 3.4e-4. The strength is a constant
  4.4% below the active-charge forecast. Post hoc, the passive charge (response to a uniform lapse gradient) is 0.9575
  of the active one at h = 0.2 and 0.9775 at h = 0.15; with it, the pairs match to 0.996–0.999. Whether the gap closes
  in the continuum is open.
- **Equivalence principle for knots (96).** For relaxed, squeezed and stretched knots the passive charge approaches
  the active charge, with a gap falling as h^2.1–2.2. Stress is felt in proportion to how it sources the field, and
  the inertia follows the Laue relation to 0.1%. An unequal-pair third-law ratio forecast in advance matched to
  0.017%. The registered extrapolations were automatic once the points were monotonic (disclosed); the exponents
  carry the content.

### 12.3 One counting rule for matter and light (97–101)

- **Matter (97).** Weighting a term by the product of the tick rates of the sites it touches (R1) gives the covariant
  weight for Dirac hops, masses and gauge links in any dimension. It gives the wrong weight for contacts where several
  fields meet at one site. In 1 + 1 D, solitary waves bound by a one-site contact fall at 1 − E_os/E (to 4e-5), while
  covariant or two-site contacts fall universally (3e-6).
- **Light (98).** R1 weights the magnetic plaquette energy N⁴, so light travels as N³ and bends by 3.008 (eikonal
  2.99–3.12). A two-cell coincidence rule (R2) gives N² and a bending of 2.00, as GR does.
- **One rule (99–101).** A single rule, U = N^(1 + ℓ + d(p − 1)), counts one tick, one rate per link crossed and one
  cell-volume factor per extra density sharing a cell. It reproduces every fermion and gauge weight in 1–3 D and
  forbids fundamental second-order scalars. In 2D, contact-bound bodies fall universally only when the contact spans
  a triangle (a 2-simplex): contacts over s = 1, 2, 4 sites miss by −(3 − s)E_int/E, as forecast (zero crossing at
  s = 2.9997). In its geometric form, every lattice variable is a count on a cell and the weight is lapse times proper
  cell geometry, and the rule is covariant in every dimension (101). A lattice Schwinger meson rules out an N² flux
  weight; its heavy-meson source extrapolation stayed unresolved.

### 12.4 The time and tensor sectors (102–107)

- **The lapse is not a wave (102).** The DK vacuum gives N a normal-sign time stiffness, the opposite sign to the
  Einstein–Hilbert term on the counted family. But a uniform change of N creates pairs only above threshold, so
  below it N follows its source adiabatically, as GR's lapse constraint does (sampled wavelengths only).
- **Tensor modes (103–107).** A direction-dependent link stretch is a genuine field, but its waves travel at
  2.7 c and K_T/K_N = 0.08, against GR's 1/4, with a large uniform (graviton-mass) term (103). The frozen cube-local
  Hodge rule gives the × shear negative stiffness (104). The Whitney (Galerkin) Hodge rule makes both polarisations
  stable and keeps the flat light cone (105–106). In a space-only sea, though, tensor waves travel at 2.2–4.9 c and
  anisotropically. Counting time like space (a 4D Euclidean sea) gives off-axis speeds 0.55–0.89 and 2K₊/K_N = 0.111.
  Pauli–Villars cancellation of the uniform term reshapes the sector, but the dependence on where the metric is
  sampled in the cell persists (107).

### 12.5 A balanced vacuum recovers one G and one light cone (108–113)

- **Supertrace balance (108).** Fermions μ and 3μ plus a Hodge-form boson pair at √5 μ satisfy STr 1 = STr M² = 0.
  As μ → 0 the tensor speeds approach 1 ([111] × 0.83, 0.93, 0.976 at μ = 0.4, 0.2, 0.1; |c − 1| ∝ μ^1.4). The one-G
  ratio 2K₊/K_N reaches 0.220, 0.238, 0.246 (GR 0.25).
- **Quadrature (109–110).** The small-mass failures of GC109 were grid error. A mapped Brillouin-zone grid
  p = u − 0.9 sin u converges as forecast from the complex root of u − a sin u = iμ.
- **The continuum limit (111–112).** At μ = 0.05 the speeds are 0.993–0.995 and the one-G ratio 0.2450. Taken to
  q → 0, the ratio is 0.2490, and K₊, K× and K_N agree with Codex's continuum Sakharov values to 1.5%. From μ = 0.1
  to 0.05 the plus stiffness, the lapse stiffness and the deficit of 2K₊/K_N from 1/4 each fall about fourfold (μ²);
  the cross stiffness does not (−0.8% to −0.53%).
- **Gauge identity and a uniform term (113).** On balanced sums, after subtraction, the diagonal gauge-mode
  stiffness g†Hg of each of three vector gauge strains is within 0.53% at L = 24; the L = 20 values moved 1–4% with
  random sign, so they were grid-limited. This is not a bound on the full identity Hg = 0, and the registered grid
  comparison (S1) still failed. The complementary full test came later: GC118–119 checked Hg on all ten metric
  components for two gauge directions at one grid (L = 16), with residuals 2.6% and 4.6% (GC118). A uniform shear term
  (a wrong-sign "graviton mass") survives; a three-condition spectrum (STr M⁰,², ⁴ = 0) reduces it.

### 12.6 Positive norm requires spinor matter (114–118)

- **A ghost (114).** Continued to real frequency, the balanced tensor kernel has a spin-2 ghost below the pair
  threshold, at 1.18–1.22 μ for the three-condition spectrum.
- **The attribution (115).** The single-flavour Weyl coefficient, from the ln m dependence of F′(0), is −55.99. That
  is −56, the value for Hodge-coupled Grassmann forms (−2 × massive forms of degree 0–3). Four Dirac spinors give +24.
  So the counted DK fermions carried the negative norm, a spin-statistics failure, and the Hodge bosons were healthy.
  This reversed the first reading of GC114 and Codex's earlier advice to replace the bosons. The attribution rests on
  the Weyl coefficient; the direct complex-frequency check of the GC114 pole did not converge (the lightest flavour
  needed about L = 40), so the pole itself is not directly verified.
- **Spinor coupling (116–117).** The 16 cochain components carry two commuting Clifford algebras, so a spin
  connection V_R = −¼ ω_μ^{ab} L^μ R_ab couples them as Dirac spinors. With it, c = +23.6 and there is no ghost, but G
  becomes lattice-scale (F(0) = 0.0625). V_R alone breaks the gauge identity by 27–42%. Lesson: test the gauge
  identity on balanced combinations, never on a lone lattice flavour.
- **Spinor Pauli–Villars (118).** Physical spinor fermions (0.1, 0.2, 0.3) plus three spinor PV fields
  (STr M⁰,², ⁴ = 0), with no Hodge bosons, pass all six predictions:
  - F(0) = 3.10e-4 against 3.1e-4 forecast;
  - no ghost below 2μ;
  - one G 0.2447;
  - speeds 0.982–0.987;
  - balanced gauge residuals 2.6% and 4.6% at L = 16.

  A uniform tensor term remains. The no-ghost check fits the kernel of one polarisation at zero spatial momentum and
  continues it below the first matter-pair threshold; it is not a full spectral analysis.

### 12.7 The uniform term, entanglement and the cosmological constant (119–121)

- **A fourth PV field (119).** STr M⁶ = 0 shrinks the uniform tensor term fourfold, but it stays wrong-sign (U1
  fails). Imposing STr M⁴ ln M² = 0 instead flips its sign and gives one G 0.2500 (2K₊/K_N = 0.25004) and
  derivative speed ratios 1.0000 ± 0.0002. These are ratios of the *subtracted* response. The raw uniform tensor term
  of that design is +7.54e-6; divided by the tensor stiffness F(0) it is Π(0)/F(0) ≈ 0.053 in lattice units, so at
  q = 0.01 the constant term is about 530 times the q² term. Whether the raw spectrum has a massless graviton is
  therefore open.
- **What the uniform term is (121, correction).** The response engine varies the metric as g = exp(h), which keeps
  the volume fixed for traceless h. A covariant Λ√g therefore contributes nothing to the uniform *tensor* term (checked
  against an exact uniform-metric calculation to 1e-9). The covariant vacuum energy appears in the trace direction
  instead. There its size matches the continuum −STr m⁴ ln m²/(4π²) per counted flavour to 6–18%. So the tensor
  uniform term of GC113–119 is a lattice artefact, not the cosmological constant. GC119's reading is withdrawn in an
  addendum; its scores stand.
- **Number = volume (121).** If each cell is a fixed unit of proper 4-volume (unimodular gravity), a covariant volume
  term cannot act on volume-preserving shear and is a constant in the fixed-volume ensemble, so the computed vacuum
  energy drops out of the dynamics with no tuning. Two limits: the lattice uniform *tensor* term survives this
  restriction, and a global cell count alone does not fix the value of Λ. The analogy with causal dynamical
  triangulations (Λ ∝ 1/√V₄) and Sorkin's causal-set estimate (Λ ~ 1/√N) holds only if the count fluctuates as in
  those ensembles, which the CVM has not shown.
- **Entanglement per area and 1/4G (120).** On a separate Kogut–Susskind Hamiltonian lattice, the taste-matched,
  PV-weighted vacuum entanglement entropy across a plane, per unit area, was compared with 1/4G from GC119's measured
  F(0) on the 4D engine, with no fit:
  - +3.7% and −1.6% for the two designs that cancel M⁴ ln M²;
  - +12.8% for M6, a lattice m⁴ ln m² term in the entanglement lattice, which fails the registered 10%.

  At half the masses, all three designs are within 3.1% of the continuum. This supports a match of continuum
  coefficients across two regulators. The PV entropies are formal (negative-weight fields are not states), so the
  entropy of a physical CVM subsystem is not established.

### 12.8 What Section 12 does and does not show

**Demonstrated, in lattice models with stated rules.** The vacuum of counted matter supplies gravity's dynamics:
- an attractive lapse stiffness;
- forces between bodies forecast from the empty-sea kernel (planar 0.7%, knots 1/d² with a 4.4% active/passive gap);
- the equivalence principle for stressed knots, with gaps falling as h²;
- one counting rule for matter and light;
- with spinor Pauli–Villars matter, two-derivative tensor coefficients close to linearised GR: one G (0.245–0.250),
  derivative speed ratios 0.98–1.00, no ghost in a fitted one-polarisation check, and gauge residuals of a few per
  cent on the tested directions.

The PV-weighted entanglement per unit area matches the induced 1/G's continuum coefficient. The covariant
cosmological term is identified, and fixing cell volume removes it from the dynamics.

**Imposed.** The lapse and metric are prescribed fields on a fixed, labelled hypercubic lattice:
- the counting rule;
- the Dirac–Kähler and spinor discretisations;
- the Pauli–Villars spectrum and its supertrace conditions.

**Not shown.** Why local rates (the metric) exist at all. Nonlinear and strong-field gravity. Moving or radiating
sources in the induced theory. A massless raw tensor spectrum: the uniform tensor artefact dominates at small q and
shrinks only with lighter PV fields. The physical status of the signed PV regulator sector. The value of Λ. G of a realistic
size: with the tested PV masses, 1/(16πG) ≈ 4e-4 per cell, very weak stiffness.

### 12.9 Next: local rates from cell counts (122, design)

A paper design (`spec/EX-GC122_design.md`) draws three conclusions:
1. A local rate cannot be a free count. If each cell chose its own "timelike" share, counting the choices would give
   the rate a local potential that screens gravity within about a lattice spacing. The rate must instead be a
   relabelling direction, which means sums over unlabelled cell complexes, as in CDT and causal sets.
2. With number = volume and proper-time slicing, the lapse is 1 everywhere. Schwarzschild takes its
   Painlevé–Gullstrand form, which is unimodular, and gravity appears as an inward flow of the cell order. That links
   back to the sink-flow picture of Section 3.
3. The smallest decisive test is in 2 + 1 dimensions, where a point mass makes a deficit angle 8πGM: in a triangulation
   that is missing cells around its worldline.

The plan was refined into three steps (`spec/EX-GC122_stage1_plan.md`). In CDT every edge has a fixed length, so a
term M × (worldline length) is the same in every configuration and couples to nothing.
- **Stage 1a:** validate a pure-gravity 2 + 1 D CDT engine against published results.
- **Stage 1b:** a heavy test particle coupled through its propagator (a sum over paths weighted e^(−M·length)) under
  the Regge action, with ⟨deficit⟩ compared with 8πG_eff M and G_eff calibrated from volume fluctuations.
- **Stage 2:** no gravity action; configurations weighted only by the counted PV matter. Before it, G_ind must be
  calibrated in 2 + 1 D with the same simplicial matter operator: the 4D M² ln M² formula does not carry over (the
  three-dimensional induced Einstein–Hilbert coefficient scales with |M|). The deficit should be measured against a
  matched no-source ensemble, by a spacetime holonomy or a calibrated coarse-grained deficit; a vertex's triangle
  count on a fluctuating slice is not yet a validated proxy. Summing unlabelled triangulations removes label
  multiplicity, but a local lapse gauge identity still needs its own demonstration.

**Stage 1a result (2026-12-06, exploratory).** The engine (`src/exgc122_nb.py`, with a Python reference) passes its
validity gates: every configuration is a simplicial manifold, and an exact detailed-balance identity built from
enumerated move counts holds. It shows the expected phases: an extended blob with a stalk at low k₀, and decoupled,
spiky slices with almost no (2,2) tetrahedra at high k₀. All four literature forecasts failed as scored. The jump sits
at k₀ ≈ 5.25 (N₃ = 8,000, T = 32). The plan had quoted about 6.24 from memory; the original paper reports 6.64 for its
periodic set-up at T = 64 with N₃ = 16,000–64,000 (and 6.42 for a free-boundary example). T = 32 was too short for
the k₀ = 3 blobs, and those runs were not stationary. A re-benchmark at the published settings comes before Stage 1b.
[Stage 1a note](../results/EX-GC122/EX-GC122_stage1a_note.md)

---

## 13. How the investigation evolved

```mermaid
flowchart TD
  A["Model G: reaction–diffusion particles<br/>(screened G field, EX002–EX007)"] --> B["Model Gc: conserved, core-consumed G<br/>1/r sourcing, 1/d² drift (EX008–MG195)"]
  B --> C["Equivalence principle fails in Gc1<br/>(EX-GC01–04)"]
  C --> D["Recoil rule: universal response<br/>per imposed inertia (EX-GC16)"]
  B --> E["Spin route 1 fails (EX-GC05–07)"]
  E --> F["Topological particle: belt trick, knot,<br/>exchange signature (EX-GC08–13)"]
  F --> G["Knot carries a Gc particle (EX-GC14–15)"]
  D --> H["Absorption gives drag, not inertia (EX-GC17)"]
  G --> I["Recoil and flow dynamics (EX-GC18–23)"]
  H --> I
  I --> J["EX-GC24A: absorption-drag obstruction"]
  J --> K["EX-GC25: frame-free field dynamics"]
  F --> L["Conservative 3D Skyrmion: stable, inertia = rest energy<br/>(EX-GC26A–B3)"]
  K --> N["Energy-coupled scalar gravity: binding energy falls<br/>(EX-GC26E1–E2)"]
  L --> N
  N --> O["Self-field 1/r, drag-free coasting, ~1/d² attraction<br/>(EX-GC26C, D, F)"]
  O --> P["Where does the coupling come from?<br/>vacuum, emergent and causal-rule screens (EX-GC27–33)"]
  P --> Q["One shared lattice structure: one cone,<br/>energy sources the clock (EX-GC34A–B)"]
  Q --> R["γ = 1 needs clock rule + covariance (34C);<br/>Regge gives GR static field (34D)"]
  R --> S["Shift link: gravitomagnetism, two light-speed waves,<br/>and a growing re-slicing mode (34E)"]
  S --> T["Y1 staggered geometry, reciprocal scalar,<br/>fixed event schedules (34F–35O)"]
  T --> U["Contested events on hypergraphs (35P–X);<br/>CRR rule catalogue exhausted (36A–C)"]
  T --> V["Clocks = events, signals = coincidences:<br/>light's factor 2 (37B)"]
  V --> W["Lapse couplings, pair networks, entanglement (37–47):<br/>matter must be relativistic"]
  W --> X["Dirac matter + coincidence-carried slowness:<br/>Newton, factor 2, β = 1 (48–51)"]
  X --> Y["Preferred frame (52) → momentum-sourced shift,<br/>local events, GR frame dragging and spin (53–61)"]
  Y --> Z["What λ = 4 counts (62–68): coincidence-rate weight<br/>reduces the depth trend; λ* 4.26 a calibration (67)"]
  Z --> AA["Free packets: stress and box affect the calibration (70–74)"]
  AA --> AB["Bound reference knots: weak-field force ratio near unity (75–81)"]
  AB --> AC["Equal-energy knots: stress sources the lapse; core flux measured (82–83)"]
  AC --> AD["Counted vacuum stiffens the lapse; forces forecast<br/>from the kernel; knots obey the EP (84–96)"]
  AD --> AE["One counting rule for matter and light (97–101)"]
  AE --> AF["Tensor sector: Hodge rules, balanced vacuum,<br/>one G and one cone as μ → 0 (102–113)"]
  AF --> AG["Spinor PV vacuum: no ghost; S/A = 1/4G;<br/>Λ removed by number = volume (114–121)"]
  AG --> M["Open: why local rates exist (rates from counts, 122);<br/>strong fields; link back to Gc"]
  U --> M
```

**Which constructions each result belongs to.** The programme changed model several times, and no single run
combines all of these properties.

| Construction | Matter | Field law supplied | Observables recovered |
|---|---|---|---|
| Model Gc (Sections 2–4, 6) | reaction–diffusion particle consuming a conserved carrier | diffusion of the carrier | 1/r field, 1/d² drift (MG195); recoil response per imposed inertia |
| Lattice knot (Section 5) | frame field with a local three-node rule | none (topology) | conserved degree, 360°/720° loop classes, classical exchange signature |
| Skyrme–Nordström reference (Section 8) | 3D Skyrme soliton | Nordström scalar coupled to energy (imposed) | inertia = rest energy, binding gravitates, 1/r self-field, ~1/d² attraction |
| Shared lattice geometry, Y1 (Section 10) | test scalar and wave packets | lapse, shift, Regge or Y1 actions (imposed) | GR's static field, light bending, gravitomagnetism (linear) |
| Event counting (Section 11) | lattice Dirac packets (spin supplied by the Dirac field) | counting rule, slowness and shift field laws, λ = 4 (imposed) | bending ratio 2.04, input G, near-unity pair ratio, axial spin precession |
| Counting with reference Skyrme knots (Sections 11.9–11.10) | Topological matter with competing gradient energies | Weighted matter Hamiltonian, variational lapse source, prescribed shift coupling | Near-unity extrapolated pair ratio; equal-energy charge contrast; finite-volume stress balance |
| Counted-Vacuum Model (Section 12) | free counted lattice fermions (Dirac–Kähler; spinor-coupled with Pauli–Villars partners) and reference knots | none: the vacuum's response to a prescribed metric is computed | attractive lapse stiffness, kernel-forecast forces, 1/d² between knots, one G, one cone, no ghost, S/A = 1/4G |

The knot's classical 360°/720° topology and the Dirac packet's supplied spin are separate; neither is shown to be the
origin of the other. The Nordström scalar source in Section 8.4 is 2E₂. The resting knot in the counting construction of Section 11.10 instead has Q = 2E₄.

The gravity, topology and inertia lines developed separately and pointed to the same candidate: a conservative,
localized, relativistic field configuration with topological stability, rest energy equal to inertial mass, and
gravitational sourcing at once. EX-GC26 showed that such a configuration works in a reference model, with a scalar
coupling chosen rather than derived. EX-GC34 then replaced the scalar with a shared lattice geometry that reproduces
GR's static and moving-source weak fields, but whose chosen kinetic action has an unstable vacuum branch. From
EX-GC36 the question became what discrete rule *produces* such a geometry. Counting events, with clocks as one-site
events and signals as two-site coincidences, gives a light-bending ratio near 2 in a supplied lapse. A momentum-sourced
shift, also built from local events, gives the moving-source part at one speed and depth, and the same coincidence
rate reduces its depth trend. The strength of the shift is still put in by hand.

---

## 14. What is and is not established

**Supported (registered or reproduced across independent checks):**
- A 1/r field and a 1/d² drift law from a conserved, core-consumed carrier (EX008, EX009, MG195 P1/P2, EX-GC09 on a
  lattice). MG195 P3 remains UNRESOLVED.

**Shown in exploratory work:**
- A universal recoil response per unit of imposed inertia in the weak regime, with a self-energy violation at strong
  consumption (EX-GC16).
- An effective inertial response from internal core dynamics, tuned and non-universal (EX-GC02).
- A stable lattice knot with exactly conserved degree, 360°/720° loop classes and the classical exchange signature
  (EX-GC12, 13).
- A knot carrying a Gc particle that sources the 1/r field and drifts at the right rate (EX-GC14, 15).
- Coasting of a particle with imposed inertia, once the transport term is included (EX-GC23).
- Absorption drag dominating medium-generated inertia, under the assumed drag law (EX-GC17, 24A).
- Universal fall of energy-coupled kinks in an external potential, and drag-free coasting, in 1+1 D (EX-GC25).
- In the Skyrme–Nordström reference model (EX-GC26, Section 8): a stable lossless 3D knot; inertial mass equal to rest
  energy (0.3% direct, 2–4% force response); universal fall of a bound pair and a single knot including binding energy
  (two resolutions); a self-generated 1/r field with active mass equal to the energy source; drag-free coasting with a
  co-moving, contracted field; mutual attraction ~1/d² at 0.90–0.96 of Newtonian strength.
- From one shared lattice structure (EX-GC34, Section 10), at linear order on a flat background: one light cone for
  the tested fields and the lapse sourced by total energy including binding (both by construction); γ = 1 selected by
  the clock rule plus a relabelling-invariant gravity energy (conditional derivation); GR's static field exactly from
  a Regge energy; GR's gravitomagnetism for a prescribed moving source and two light-speed wave modes once a shift
  link is added.
- The original shift action has an off-axis vacuum instability. Staggered Y1 passes the subsequent linear benchmarks and supports weak scalar-source curvature and leading-order feedback tests (EX-GC34F–R). The tested nonlinear completions leave measurable compatibility defects (EX-GC34S–Z).

- From event counting (EX-GC36–68, Section 11), on lattices and at weak field: a bending ratio of 2.04 relative to a
  one-site signal, with the absolute angle 9.6% high (37B); PPN β = 1 predicted analytically by slowness transport
  (49); a declared Dirac-matter model that recovers its input G and relative light-cone slopes, with failed absolute
  field speed and probe fall (51); a pair ratio brought near unity at one speed and depth by a momentum-sourced shift
  (53, 55); axial spin precession within about 1% of the weak-field rate in a one-way pre-reflection test (61); and a
  4.5- to 37-fold smaller depth trend once the shift's source is weighted by the two-site coincidence rate (66).

- From the counted vacuum (EX-GC84–121, Section 12): induced lapse stiffness with the attractive sign; kernel-forecast forces (planar 0.7%, knots 1/d² with a 4.4% gap); the equivalence principle for stressed knots as h → 0; one counting rule for matter and light; with spinor Pauli–Villars matter, two-derivative tensor coefficients near linearised GR (one G 0.245–0.250, derivative speed ratios 0.98–1.00 after subtracting the uniform term), no ghost in a fitted one-polarisation check, gauge residuals 2.6–4.6% on two directions; the PV-weighted entanglement per area matching the induced 1/G's continuum coefficient (−1.6% and +3.7%; +12.8% where a lattice term is uncancelled); the covariant Λ identified in the volume direction.

- In the counting construction with reference knots, the held-out moving-pair force forecast passed. The weak-field continuum extrapolation is consistent with unity for that observable. For a single knot, internal stress changes the active source at matched energy, and the early-time core balance includes measurable surface transfer and a lattice residual (Sections 11.9–11.10).

**Open questions:**
- Why local rates (the metric) exist: in the CVM they are prescribed fields on a labelled lattice (Section 12.9).
- A realistic G: the tested Pauli–Villars spectrum gives very weak stiffness (1/(16πG) ≈ 4e-4 per cell).
- The lattice uniform tensor term, which dominates the raw response at small q (Π(0)/F(0) ≈ 0.053) and shrinks only with lighter Pauli–Villars fields; whether the raw tensor spectrum is massless.
- The physical status of the signed Pauli–Villars regulator fields, and of a PV-weighted entropy as a subsystem entropy.
- The value of Λ: fixed cell volume removes the computed vacuum energy from the dynamics but does not set Λ.
- Derivation of universal tick and hop weights, the variational source and λ = 4 from microscopic dynamics. Packet crossings depend on preparation; the knot benchmark retains the input value of 4.
- A reciprocal interaction that simultaneously retains the successful depth and conservation benchmarks (GC70).
- Lorentz covariance of the link dynamics itself, which the λ = 4 target (62) presupposes.
- A discrete tally of events that produces these weights, rather than operators with the weights written in.
- Inertia or gravity that arises in Model Gc itself without being imposed. In the reference model, inertia follows
  from relativistic field dynamics and gravity from a chosen energy coupling.
- Stable nonlinear lattice dynamics with exact finite-spacing constraint propagation. Staggered Y1 passed the tested linear vacuum benchmarks. Its nonlinear use is approximate.
- A knot and geometry evolved together from one fully varied action. GC35B/D tested static sources and leading feedback at rest. The full stress remained above the compatibility threshold.
- Non-linear gravity on the shared lattice: perihelion shift, strong fields, and orbits.
- Where the coupling comes from: EX-GC34 supplies the shared metric and the clock rule rather than deriving them.
- Any link between the shared lattice geometry and Model Gc's consumed carrier or its reaction–diffusion particles.
- Quantum spin, a quantum exchange phase, or fermionic statistics.
- Causal invariance of competing rewrite matches. GC35F shows order independence for a fixed versioned dependency graph.
- Lattice convergence of Model Gc's consumption S (it differs by about 10% between h = 0.5 and 0.4), and of the 26F
  attraction (one resolution).

---

## 15. Research direction

**Summary claim.** Across several lattice models, local rules reproduce selected weak-field observables, including
a relative light-deflection factor near two and axial spin precession near the weak-field GR rate. The experiments
constrain how matter must couple to a lattice field. Deriving the coupling, its normalisation, and a reciprocal
dynamics from the underlying event or entanglement model remains open.

**Current priority.** EX-GC122: local rates from cell counts. The design (Section 12.9) argues that rates must be relabelling directions of an unlabelled cell complex, not free local counts. It proposes a 2 + 1 D causal-triangulation test in which a point mass's deficit angle, a count of missing cells, is compared with 8πG_ind M. The sequence is: validate a pure-gravity engine against published results (Stage 1a, engine valid but benchmarks not yet reproduced; next a re-benchmark at the published T = 64, N₃ = 16,000–64,000); a propagator-coupled source under Regge gravity (1b); then the matter-only induced test (Stage 2), after an independent 2 + 1 D calibration of G_ind with the same simplicial matter operator. [Design](../spec/EX-GC122_design.md) · [Stage 1a note](../results/EX-GC122/EX-GC122_stage1a_note.md)

**A focused 4D check alongside.** Lower the whole GC119 spinor/PV spectrum relative to the cutoff and track the raw uniform tensor term against the gradient term, with all four gauge directions and a matched matter cone. This asks whether the near-GR coefficients approach a massless, constrained tensor sector. It is distinct from GC122, which asks whether the geometry responds to matter once the geometry itself can vary.

**Previous priority (GC84, now complete).** GC84 Stage A passed: the stressed knots' mean core stress returned toward the relaxed control within the 20% band (Section 12 preamble).

**Beyond this benchmark.** The basic mechanism question is what microscopic dynamics generate the tick and hop weights and the common variational coupling. A clean outgoing pulse would also separate the gravitational source of radiation from a static knot tail. Extending the tested force law to other speeds, orientations and matter preparations remains a separate test of universality.

**Earlier lines.** Projected Y1 is the reciprocal scalar reference within the measured regime. Section 10.8 records the native and soft Skyrme tests, the static and reciprocal clock results, and the competing-event counterexamples. The continuum knot and static lens campaigns pause at this boundary. Carrier graph equivalence is the next open programme question. Moving knots require a compatible full source. The non-local projector is a solver for the reciprocal reference problem. A [competing-event design note](../docs/EX-GC35_competing_event_causal_invariance.md) specifies a graph equivalence test beyond fixed-version scheduling.

Causal invariance concerns update-order equivalence. Coordinate symmetry concerns redundant descriptions of one geometry and the identities relating its equations. A first-order tetrad and connection formulation would change the variables and action, with additional connection, gluing and constraint work. It remains a paper-level option. [Formulation note](../docs/EX-GC34_symmetry_and_direction.md)

The origin of the universal energy coupling, its relationship to the reaction–diffusion carrier, and collective-coordinate quantisation remain open.

---

## Appendix A. Study index

| ID | Topic | Outcome in one line | Attribution or status |
|---|---|---|---|
| EX002–EX007 ([records](https://github.com/RichardBenear/Model-Gc/tree/main/docs/lineage)) | Model G gravity (parent repo) | Bulk reactions screen G (and net G is zero); only screened wells | Claude |
| EX008–EX010 ([records](https://github.com/RichardBenear/Model-Gc/tree/main/results)) | Model Gc design, pair interaction, charge | 1/r field, 1/d² drift, mirror charges | Claude |
| MG195 ([records](https://github.com/RichardBenear/Model-Gc/tree/main/results/MG195_inverse_square)) | Inverse-square (confirmatory) | P1, P2 supported; C2 pass; P3 unresolved | Claude, PI closed |
| [EX-GC01–04](https://github.com/RichardBenear/Model-Gc/tree/main/results/EX-GC01) | Equivalence principle in Gc1 | Non-universal across types and composites | Claude |
| [EX-GC05–07](https://github.com/RichardBenear/Model-Gc/tree/main/results/EX-GC05) | Rotation / clock | Failed | Claude |
| [EX-GC08–11](https://github.com/RichardBenear/Model-Gc/tree/main/results/EX-GC08) | Belt trick, tokens, tether, exchange | 720° works; tether gives no exchange sign | Claude |
| [EX-GC12–15](https://github.com/RichardBenear/Model-Gc/tree/main/results/EX-GC12) | Knot particle | Stable, conserved, exchange signature, carries a drifting Gc particle | Claude |
| [EX-GC16](https://github.com/RichardBenear/Model-Gc/tree/main/results/EX-GC16) | Recoil rule | Universal response per imposed inertia (weak), 1/d² | Claude |
| [EX-GC17](https://github.com/RichardBenear/Model-Gc/tree/main/results/EX-GC17) | Drag | Drag, not inertia; universal terminal speed | Claude |
| [EX-GC18–21](https://github.com/RichardBenear/Model-Gc/tree/main/results/EX-GC18) | Recoil on knot; flow field; wave G | Body motion works; coasting loss later traced to a defect | Claude |
| [EX-GC22–23](https://github.com/RichardBenear/Model-Gc/tree/main/results/EX-GC22) | Flow-model defect; transport term | Particle coasts with imposed inertia | ChatGPT (Claude review) |
| [EX-GC24A](https://github.com/RichardBenear/Model-Gc/tree/main/results/EX-GC24) | Medium-generated inertia | Coasting time 0.043/0.0022 under assumed drag; scales as S² | ChatGPT (Claude review) |
| [EX-GC25](https://github.com/RichardBenear/Model-Gc/tree/main/results/EX-GC25) | Frame-free medium | 1+1 D kinks: energy coupling universal in external potential; coasting | Claude |
| [EX-GC26A](https://github.com/RichardBenear/Model-Gc/tree/main/results/EX-GC26A), [26A2](https://github.com/RichardBenear/Model-Gc/tree/main/results/EX-GC26A2) | 3D Skyrmion on a lattice | Stable, lossless, exact degree; 4 of 8 registered criteria fully met, 1 partly (lattice shortfalls explained) | Claude; ChatGPT (A2) |
| [EX-GC26B](https://github.com/RichardBenear/Model-Gc/tree/main/results/EX-GC26B), [26B2](https://github.com/RichardBenear/Model-Gc/tree/main/results/EX-GC26B2), [26B3](https://github.com/RichardBenear/Model-Gc/tree/main/results/EX-GC26B3) | Inertial mass | Boosts Lorentz-correct to ~1–2%; M_i = E₀ to 0.3%; O(h²) energy-current gap | ChatGPT (Claude review) |
| [EX-GC26E1](https://github.com/RichardBenear/Model-Gc/tree/main/results/EX-GC26E1), [26E2](https://github.com/RichardBenear/Model-Gc/tree/main/results/EX-GC26E2) | Fall of single knot vs bound pair | Ratio 0.988–1.009 (h = 0.15); binding energy gravitates; control violation seen | Claude, PI closed |
| [EX-GC26C](https://github.com/RichardBenear/Model-Gc/tree/main/results/EX-GC26C) | Knot sources its own field | 1/r, active mass = source; B2/B1 1.936 | Claude, PI closed |
| [EX-GC26D](https://github.com/RichardBenear/Model-Gc/tree/main/results/EX-GC26D) | Coasting with own field | No drag (≤ 7e-5); field co-moves, contracted | Claude, PI closed |
| [EX-GC26F](https://github.com/RichardBenear/Model-Gc/tree/main/results/EX-GC26F) | Two-knot attraction | ~1/d², 0.90–0.96 of Newtonian; supported narrowly | Claude, PI closed |
| EX-GC27A/B, 28A–H, 29A ([records](https://github.com/RichardBenear/Model-Gc/tree/main/results)) | Vacuum responses, induced gravity | No free universal coupling; Sakharov term recovered; extra scalars non-universal | ChatGPT (Claude review), PI closed |
| [EX-GC30A–B3](https://github.com/RichardBenear/Model-Gc/tree/main/results/EX-GC30A) | Emergent common geometry | Tuning fails under density; sector metrics split | ChatGPT (Claude review), PI closed |
| [EX-GC31A–33A](https://github.com/RichardBenear/Model-Gc/tree/main/results/EX-GC31A) | Causal rules, relational vacua | Causal invariance does not give one cone; universal source needs lapse ∝ total energy | ChatGPT (Claude review), PI closed |
| [EX-GC34A](https://github.com/RichardBenear/Model-Gc/tree/main/results/EX-GC34A), [34A-r](https://github.com/RichardBenear/Model-Gc/tree/main/results/EX-GC34Ar) | One cone on shared links; prescribed bending | 68/69 (34A-r); bending ratio 2.004 GR-like, ~0 Nordström; 34A readout NOT MET (wrap) | Claude, PI closed |
| [EX-GC34B](https://github.com/RichardBenear/Model-Gc/tree/main/results/EX-GC34B) | Sources of lapse and spatial metric | Lapse source = energy (incl. binding); static stress → 0 as h²; 5/6 (plan slip) | Claude, PI closed |
| [EX-GC34C](https://github.com/RichardBenear/Model-Gc/tree/main/results/EX-GC34C) | What selects γ | Clock rule + covariance → γ = 1; neither alone | Claude, PI closed |
| [EX-GC34D](https://github.com/RichardBenear/Model-Gc/tree/main/results/EX-GC34D) | Regge × lapse | Exact linear GR static field; P5 FAIL on the ray ratio (packet inside), likely coordinate readout; shift needed | Claude, PI closed |
| [EX-GC34E](https://github.com/RichardBenear/Model-Gc/tree/main/results/EX-GC34E) | Shift link + DeWitt kinetic | Gravitomagnetism to 4e-4; two light-speed waves plus a growing re-slicing mode (post hoc); mode-count method FAIL | Claude, PI closed |
| F–H ([34F](../results/EX-GC34F), [34G](../results/EX-GC34G), [34H](../results/EX-GC34H)) | Shared lattice geometry | Original-action stability and kinetic fits | PI closed |
| I–L ([34I](../results/EX-GC34I), [34J](../results/EX-GC34J), [34K](../results/EX-GC34K), [34L](../results/EX-GC34L)) | Shared lattice geometry | Linear re-slicing and moving-source error | PI closed |
| M–O ([34M](../results/EX-GC34M), [34N](../results/EX-GC34N), [34O](../results/EX-GC34O)) | Shared lattice geometry | Staggered Y1 and scalar conservation identities | PI closed |
| P–R ([34P](../results/EX-GC34P), [34Q](../results/EX-GC34Q), [34R](../results/EX-GC34R)) | Shared lattice geometry | Weak scalar curvature, kinetic and leading feedback tests | PI closed |
| S–U ([34S](../results/EX-GC34S), [34T](../results/EX-GC34T), [34U](../results/EX-GC34U)) | Shared lattice geometry | Next-order compatibility, homogeneous mode and isolated benchmark | PI closed |
| V–Z ([34V](../results/EX-GC34V), [34W](../results/EX-GC34W), [34X](../results/EX-GC34X), [34Y](../results/EX-GC34Y), [34Z](../results/EX-GC34Z)) | Shared lattice geometry | Nonlinear symmetry candidates and their limits | PI closed |
| [35A](../results/EX-GC35A), [35C](../results/EX-GC35C), [35E](../results/EX-GC35E), [35G](../results/EX-GC35G) | Reciprocal scalar | Short-window checks, long-time drift, projected refinement | PI closed |
| [35B](../results/EX-GC35B), [35D](../results/EX-GC35D) | Static Skyrme source | Energy-only control and full-stress compatibility gap | PI closed |
| [35F](../results/EX-GC35F) | Local fixed event graph | Schedule equality and a stale-read control | PI closed |
| [35H](../results/EX-GC35H) | Native Skyrme stress | Smaller residual and a unit-vector reaction counterexample | PI closed |
| [35I](../results/EX-GC35I) | Prescribed local clocks | Event counts, redshift, and wave-normal rotation across a lapse step | PI closed |
| [35J](../results/EX-GC35J) | Soft Skyrme constraint | Link chain-rule counterexample | PI closed |
| [35K](../results/EX-GC35K) | Matter-sourced event clocks | Near-doubling of bend with remaining absolute error | PI closed |
| [35L](../results/EX-GC35L), [35O](../results/EX-GC35O) | Carrier histories and reciprocal clocks | Ledger agreement with inequivalent competing-event graphs | Exploratory, PI CLOSED 2026-11-24 |
| [35M](../results/EX-GC35M) | Local constraint damping | Residual reduction with failed accuracy gates | Exploratory, PI CLOSED 2026-11-24 |
| [35N](../results/EX-GC35N) | Lens refinement | Stable bend ratio and a remaining absolute difference | Exploratory, PI CLOSED 2026-11-24 |
| [35P–X](../results/EX-GC35P) | Contested events on hypergraphs | Only independent hops and non-overlapping exclusion pass graph equivalence; anchored joins not found | ChatGPT, PI closed |
| [36A–C](../results/EX-GC36A) | CRR rule catalogue, causal invariance | No order-free, persistent particle with rejoining branches; catalogue exhausted | Claude, PI closed |
| [37A](../results/EX-GC37A) | Induced gravity on Y1 | Right-sign spin-2 stiffness; c_g ≈ 0.6–0.8 and a mass term; Pauli–Villars restores c_g = 1 | Claude, PI closed |
| [37B](../results/EX-GC37B) | Gravity as event counting | Two-site coincidences give light's factor 2 (bend 2.04, Shapiro 2.00–2.08); P2 FAIL as registered (stencil dispersion) | Claude, PI closed |
| [37C](../results/EX-GC37C), [37D](../results/EX-GC37D) | Moving source; stochastic coincidences | Diffusing carrier has a preferred frame, a wave field does not; per-event randomness pumps energy | Claude, PI closed |
| [38A](../results/EX-GC38A), [38B](../results/EX-GC38B), [39A](../results/EX-GC39A) | Entanglement and the coupling | Area law partly matches 1/4G; Bisognano–Wichmann holds; Tolman response ~60%; G not in Jacobson's form | Claude, PI closed |
| [39B](../results/EX-GC39B), [39C](../results/EX-GC39C) | What the lapse acts on; free-field radiation | Only light-like matter responds correctly; a free lapse radiates 1/6 of GR | Claude, PI closed |
| [40A](../results/EX-GC40A), [40B](../results/EX-GC40B), [40C](../results/EX-GC40C), [41](../results/EX-GC41) | Counting on networks | Area fixed but not G; counting works without a lattice (delays robust, bending noisy); hub is a defect | Claude, PI closed |
| [42](../results/EX-GC42)–[46](../results/EX-GC46) | Pair networks with an energy-sourced lapse | 1/r only after vacuum subtraction; mass not universal; clock/space split fixes EP; binding does not gravitate | Claude, PI closed |
| [47](../results/EX-GC47), [47R](../results/EX-GC47R) | Two bound heavy pairs | Predicted coefficient, but ~1.2e-4 of Newtonian acceleration (inertia not tied to energy) | Claude, PI closed |
| [48](../results/EX-GC48) | Wilson–Dirac fermion | Relativistic dust; contact-bound composites are not relativistic | Claude, PI closed |
| [49](../results/EX-GC49), [50](../results/EX-GC50) | Coincidence-carried rate field; vacuum subtraction | Slowness transport gives β = 1 (N transport gives −½); clock-side subtraction natural | Claude, PI closed |
| [51](../results/EX-GC51) | One declared model end to end | G_eff = 1 to 3e-5, one cone, momentum balance 1.4%; β separation as coded, field speed (1.08), probe fall (P3) and the b = 8 Shapiro clause (2.076) failed as registered | Claude, PI closed |
| [52](../results/EX-GC52), [53](../results/EX-GC53) | Preferred frame; link shift | R = 1.115 without shift; shift with λ = 4 gives 0.9975 (λ* 3.91 at one depth) | Claude, PI closed |
| [54](../results/EX-GC54), [55](../results/EX-GC55), [56](../results/EX-GC56) | Source rules; one interaction; substrate drift | Doppler-squared count R = 1.019; P/P conserving, R = 0.9986; −β·P is a real directed transfer | Claude, PI closed |
| [57](../results/EX-GC57), [58](../results/EX-GC58) | Frame dragging three ways; shift as events | Agree to 0.5%; plaquette events add the spin term; order-free to (β dt)² | Claude, PI closed |
| [59](../results/EX-GC59), [60](../results/EX-GC60) | Spin source to spin probe; detector response | On-axis 0.977–0.987 of GR; in-plane misses are a readout effect | Claude, PI closed |
| [61](../results/EX-GC61) | Shift as a travelling event field | Wave law to 8e-5; probe reads free-space GR (J 1.007); switch-on radiation | Claude, PI closed |
| 62 ([note](../docs/EX-GC62_lambda4_counting.md)) | What λ = 4 counts (paper only) | λ = 2(1 + γ) = 2(D − 1)/(D − 2) is the α₁ = 0 condition | Claude, PI closed |
| [63](../results/EX-GC63), [64](../results/EX-GC64) | Count per local tick; transfer; reciprocity; hybrid spin | R = 1.0028 untuned; offset transfers; no spin term; reciprocal R 1.0093; plane spin 0.9857 | Claude, PI closed |
| [65](../results/EX-GC65) | Plane spin miss; depth vs box | Near-field shape, predicted to 3e-4; R(P) depth slope is physics (box changes it 1.8%) | Claude, PI closed |
| [66](../results/EX-GC66) | λ at linear order; coincidence-rate weight | λ*(κ → 0) ≈ 4.26; PN2 depth-flat; P3 FAIL (strength formula); reciprocal overshoots | Claude, PI closed |
| [67](../results/EX-GC67) | Held-out 4.26; spacing reduced to two-thirds; scalar control | κ₀/3 predicted (P1–P3 PASS); refinement changes λ = 4 and λ = 0 alike; weighted rule not run fine; V = 0.3 P row FAIL | Claude, PI closed |
| [68](../results/EX-GC68) | Weighted calibration on a finer lattice; speed dependence | λ*(κ₀/2) 4.28 → 4.32 (stable); γ_E normalisation 4.14; λ*(V) 4.36/4.28/4.22; P4, P5 FAIL at V = 0.3 | Claude, PI closed |
| [69](../results/EX-GC69) | Field generation; boosted preparation; width scan | Static shift/lapse charge ratio predicts pair λ*(V) to 0.02; boost and width predictions FAIL; λ* 4.48/4.28/4.10 vs width | Claude, PI closed |
| [70](../results/EX-GC70/) | Reciprocity and energy drift | Improved energy balance; depth and crossing gates missed | Exploratory |
| [71](../results/EX-GC71/) | Fixed-width packet mass scan | Two of four predictions passed | Exploratory |
| [72](../results/EX-GC72/) | Low-stress packet crossings | Four predictions passed; zero-stress intercept extrapolated | Exploratory |
| [73](../results/EX-GC73/) | Extended-pair linear force | Validation gate missed | Exploratory |
| [74](../results/EX-GC74/) | Box dependence of absolute forces | Four predictions missed; larger-box explanation post hoc | Exploratory |
| [75](../results/EX-GC75/) | Reference knot stress and source | Rest charge matches weighted energies | Exploratory |
| [76](../results/EX-GC76/) | Evolved knot-pair estimator | Full-window force predictions failed | Exploratory |
| [77](../results/EX-GC77/) | Relaxation and mismatched controls | Control drift prevents gravitational inference | Exploratory |
| [78](../results/EX-GC78/) | Identical-state field subtraction | Rest pull and shift slope passed; three predictions missed | Exploratory |
| [79](../results/EX-GC79/) | Controlled spacing series and separation law | Seven of nine passed; fixed-G intercept below unity | Exploratory |
| [80](../results/EX-GC80/) | Knot tightening and field strength | Five of six passed; field-strength prediction missed | Exploratory |
| [81](../results/EX-GC81/) | Joint weak-field and spacing limit | Six predictions passed for the tested preparation | Exploratory |
| [82](../results/EX-GC82/) | Equal-energy stressed knots | Static stress contrast; cancellation and radiation unresolved | Exploratory |
| [83](../results/EX-GC83/) | Finite-volume dilation balance | Face term resolves early drift; stationary control failed | Exploratory |
| [84](../results/EX-GC84/) | Multi-window binding test (Stage A) | P2 passed: stressed knots' mean core stress returns toward the control; radiation vs averaging unresolved; 15.7 core-h over cap | Exploratory, PI closed |
| [85](../results/EX-GC85/) | Scalar vacuum stiffness of the lapse | K > 0 (attractive); tadpole and mass term ~84 K | Exploratory, PI closed |
| [86](../results/EX-GC86/) | Local normal ordering | Periodic Poisson field to 1–2%; source T⁰⁰ + Tⁱⁱ; LNO chosen | Exploratory, PI closed |
| [87](../results/EX-GC87/) | Wilson fermion stiffness | K_f positive, ~13 × scalar | Exploratory, PI closed |
| [88](../results/EX-GC88/) | Wilson weight placement | Sign kept; size ×5–6 | Exploratory, PI closed |
| [89](../results/EX-GC89/) | Regulator curvature coupling | Minimal regulator unstable; Lichnerowicz positive; sign set by curvature coupling | Exploratory, PI closed |
| [90](../results/EX-GC90/) | Dirac–Kähler vacuum | K_DK +4.86, no regulator; conditional G 0.0161 | Exploratory, PI closed |
| [91](../results/EX-GC91/) | Planar source–probe test | Mostly failed (nonlinear charges); attraction at all d | Exploratory, PI closed |
| [92](../results/EX-GC92/) | Prospective planar force test | Passed: energy 0.70%, force 0.75% | Exploratory, PI closed |
| [93](../results/EX-GC93/) | 3D point defects | Forecast to 1.7%; direction-dependent sign (charge pattern) | Exploratory, PI closed |
| [94](../results/EX-GC94/) | Smoothed sources (screen) | Attractive for σ ≥ 0.75; no monopole window at L ≤ 32 | Exploratory, PI closed |
| [95](../results/EX-GC95/) | Two DK-coupled knots | Attract, 1/d² (−2.007), isotropic; 4.4% below forecast (passive charge) | Exploratory, PI closed |
| [96](../results/EX-GC96/) | Equivalence principle for knots | All six passed; gaps ∝ h^2.1 | Exploratory, PI closed |
| [97](../results/EX-GC97/) | Counting rule R1 for matter | Covariant for hop/mass/gauge; one-site contacts violate EP as forecast | Exploratory, PI closed |
| [98](../results/EX-GC98/) | Counting light | R1 bends ×3; two-cell rule ×2 | Exploratory, PI closed |
| [99](../results/EX-GC99/) | One rule U | Covariant for all fermion and gauge terms; no fundamental second-order scalars | Exploratory, PI closed |
| [100](../results/EX-GC100/) | Contacts in 2D | Universal only for triangle contacts | Exploratory, PI closed |
| [101](../results/EX-GC101/) | Geometric counting; Schwinger meson | Covariant in all d; N² flux ruled out; heavy meson unresolved | Exploratory, PI closed |
| [102](../results/EX-GC102/) | Lapse time stiffness | Normal sign; N adiabatic below threshold | Exploratory, PI closed |
| [103](../results/EX-GC103/) | Link-stretch tensor modes | Field-like but c_T 2.7, K_T/K_N 0.08 | Exploratory, PI closed |
| [104](../results/EX-GC104/) | Cube-local Hodge tensor sector | × shear negative stiffness | Exploratory, PI closed |
| [105](../results/EX-GC105/) | Whitney Hodge rule | Stable; flat cone kept; tensor speeds 4.3–4.8 | Exploratory, PI closed |
| [106](../results/EX-GC106/) | Whitney rule, 4D sea | Stable; off-axis 0.55–0.89; one-G 0.111 | Exploratory, PI closed |
| [107](../results/EX-GC107/) | PV cancellation and placement | Placement dependence persists | Exploratory, PI closed |
| [108](../results/EX-GC108/) | Supertrace-balanced vacuum | Speeds → 1, one-G → 0.246 as μ → 0 | Exploratory, PI closed |
| [109](../results/EX-GC109/) | Smaller mass | Grid error; unresolved | Exploratory, PI closed |
| [110](../results/EX-GC110/) | Quadrature pilot | Mapped grid a = 0.9 converges | Exploratory, PI closed |
| [111](../results/EX-GC111/) | Tensor channels at μ = 0.05 | Speeds 0.993–0.995; one-G 0.2450 | Exploratory, PI closed |
| [112](../results/EX-GC112/) | q → 0 limit | One-G 0.2490; K within 1.5% of continuum | Exploratory, PI closed |
| [113](../results/EX-GC113/) | Gauge identity; uniform term | Gauge 0.53% (L 24); uniform tensor term | Exploratory, PI closed |
| [114](../results/EX-GC114/) | Lorentzian continuation | Spin-2 ghost below threshold | Exploratory, PI closed |
| [115](../results/EX-GC115/) | Ghost attribution | Weyl −56: DK fermions negative-norm | Exploratory, PI closed |
| [116](../results/EX-GC116/) | Spinor coupling V_R | No ghost; c +23.6; G lattice-scale | Exploratory, PI closed |
| [117](../results/EX-GC117/) | One-G and gauge with V_R | 0.163; single-flavour gauge test a design flaw | Exploratory, PI closed |
| [118](../results/EX-GC118/) | Spinor Pauli–Villars | All six passed; one-G 0.2447 | Exploratory, PI closed |
| [119](../results/EX-GC119/) | Fourth PV field | U1 failed; M4ln one-G 0.2500 (reading corrected in 121) | Exploratory, PI closed |
| [120](../results/EX-GC120/) | Entanglement vs induced G | S/A = 1/4G to −1.6/+3.7%; M6 +12.8% (E1, E2 failed) | Exploratory, PI closed |
| [121](../results/EX-GC121/) | Λ and number = volume (paper) | Λ in the volume direction; uniform tensor term is lattice | Exploratory, PI closed |
| [122](../spec/EX-GC122_design.md) | Rates from cell counts (design); Stage 1a 2 + 1 D CDT engine | Design: 2 + 1 D deficit test. Stage 1a: gates C1, C2 pass; F1–F4 fail (transition k₀ ≈ 5.25 at T = 32, N₃ = 8,000; box too short) | Design; [1a exploratory](../results/EX-GC122/EX-GC122_stage1a_note.md) |

Each study's note is in `results/<ID>/` (EX002–EX007 in `docs/lineage/`); plans in `explore/LOG.md` and `spec/`;
figures in `paper/figures/`.

## Appendix B. Protocol status
Exploratory studies used the PI's go-ahead in words, an `explore/LOG.md` entry before running and a 2 core-hour cloud
cap (raised by the PI for runs on his PC). Known deviations are recorded in the log: EX-GC24A ran without a log row and
its plan was committed with its results; EX-GC26A used 2.4 core-hours against the 2-hour cap; the EX-GC26D far-field
taper spoiled the registered co-motion readout at d ≥ 3 (a plan flaw, checked afterwards with a field-only run);
EX-GC26F used 6.4 PC core-hours against a planned ~5. Only MG195 is confirmatory. Same-author recomputations are not
independent replications.

EX-GC34 deviations, all recorded in the study notes:
- 34A: the registered readout failed because packet tails wrapped around too small a periodic box (a plan flaw). It
  was rerun as 34A-r with a different readout.
- 34B: one criterion failed because of a formula slip in the plan.
- 34D: the joint packet-and-ray light-bending window (P5) failed on the ray ratio (2.0615 against 2.06), most likely
  because the plan used a finite-distance, coordinate-dependent readout. The study note first said both ratios
  missed; corrected 2026-11-23.
- 34E: the wave-mode count failed because the planned method breaks on a singular pencil. After closure, ChatGPT's
  review found, and a post hoc check confirmed, a growing vacuum mode that the registered code and my post hoc scan
  had both filtered out (real roots and real frequencies only). The study note and this paper were corrected; the
  closure stands as a record, with the correction attached.

EX-GC36–67 deviations, all recorded in the log and the study notes:
- 37B: P2 failed as registered (stencil dispersion in the bending readout).
- 51: four clauses failed as registered: the β separation as coded (1.06; post hoc 1.000), the field signal speed
  (1.08, shared with light), the probe fall (the comparator omitted a velocity term and the probe sizes differed) and
  the b = 8 Shapiro clause (2.076).
- 56 used about 2.2 core-h against the 2 core-h cap (slow cases were not paused; Claude's error).
- 63: the mirror check C2 first used a wrongly built reversed packet (fixed before the scored runs). Its 1.5e-11 miss
  was later traced to the mirror image of spin up being spin down (64: mirror-exact to 1.8e-16). The P5 threshold
  assumed canonical P has no resting moment; it has 9.9%.
- 64: the hybrid spin missed in the plane (0.9857 against 0.993 ± 0.003).
- 65: the cap was raised by the PI from 2 to 2.2 core-h after the first runs projected about 2.05. The registered
  shear-response explanation was wrong; the miss is the source's near field.
- 66: P3 failed: the t = 0 strength formula underpredicts N-weighted sources by 20–60%.
- 67: P4 failed on the plain-rule row (V = 0.3: 1.0027 against 1.0070 ± 0.003).
- 69: P1–P4 failed (boosted preparation and width scan); C2 (approximate boost) and C3 (width scan changed the depth) failed.
- 68: P4 and P5 failed at V = 0.3 (λ-slope and scalar-only growth 2.53 and 2.49 against 2.25).

GC70–83 remain exploratory. GC73 failed its validation gate. GC74’s box-size attribution followed its registered misses. GC76–77 retained the failed evolved-force scores. GC82 dynamics were reduced to one spacing with PI approval after the timing pilot. GC83 revised its stress-trace comparison before evolution; the dimensionally inconsistent clause of R2 was unscored. Independent analyses of archived records share the original kernel and trajectories.

GC84–122 remain exploratory. Registered failures, later numerical checks and revised interpretations, all recorded in the study notes:

| Study | Registered outcome | Later numerical check | Revised interpretation |
|---|---|---|---|
| 91 | S3–S8 failed (nonlinear defect charges; S6 badly designed) | Post hoc charges + kernel within 1%; Codex: weak-limit fit biased 55% | Prospective test moved to 92 (passed) |
| 93 | Forecast passed (1.7%); point sources repel along two directions | — | Charge-profile effect, not images (Codex) |
| 95 | P3, P5a, P6 failed (4.4% below active charge) | Passive charge explains pairs to 0.996–0.999 (post hoc) | Tested prospectively in 96 |
| 97, 101 | B2 failed (97); B2, B3 failed (101) | — | Bounds too tight / heavy mesons; disclosed |
| 103, 104 | T3–T5 (103) and C2–C5 (104) failed, disclosed pre-run | Codex: real superluminal pole (103); growing roots (104) | Lattice tensor sector unhealthy before 105–106 |
| 108 | S1 (coarse grid), P3, P5 narrowly failed | L = 20 agrees with L = 16 to 0.2% | Grid error at L = 12 |
| 109 | S1 failed; μ = 0.05 unresolved | 110: a = 0.9 mapped grid converges | Grid error |
| 112 | P3, P4 failed | — | Finite-q and lattice terms nearly cancel in 111's plateau |
| 113 | S1 (stop before the grid finished), P1 failed; registered reconstruction check failed (0.62) | L = 24 addendum: gauge-mode g†Hg ≤ 0.53% (not full Hg; S1 still failed) | Uniform term = lattice graviton mass; corrected 112's "EH" claim |
| 114 | P4 and S1 (continuation fit spread) failed | Direct complex-frequency check unconverged (115) | Ghost attributed to the fermions' Hodge coupling (115), not the bosons |
| 117 | Q1 failed; single-flavour gauge test was a design flaw | — | Test gauge identities on balanced combinations |
| 119 | U1 failed (uniform term still wrong-sign) | — | "Cosmological term" reading withdrawn by 121: the tensor term is a lattice artefact |
| 120 | E1, E2 failed for M6 (+12.8%) | M6 gap 3.1% at μ = 0.05 | Lattice m⁴ ln m² term; continuum coefficient match |
| 122 (1a) | F1–F4 failed; C2 at 10⁷ moves narrowly failed (8×10⁷ form passed, set before production) | — | Box too short, not stationary; forecast value misquoted (6.24 vs 6.64) |

Budget overruns: GC93 used 3.05 core-h (cap raised to 3.5); GC110 2.42 core-h (cap 3); GC113 2.35 core-h including its approved grid addendum. GC84 used 15.7 core-h against a cap of 12 (parallel jobs ran slower than the solo benchmark).

The post hoc analyses are labelled as such, and none re-scores a registered result.

## Appendix C. Revision record

**Rename (2026-12-06, PI).** This document is a chronological record of the programme, not a paper. It and all earlier editions were renamed from `paper/Model_Gc_white_paper_v0.x.md` (and `_draft_v0.1/0.2`) to `paper/Exploration_History_v0.x.md` (and `Exploration_History_draft_v0.1/0.2`). Version numbering continues. Contents of earlier editions are unchanged; Codex review files keep their original names in `review/`. A publishable paper on the Counted-Vacuum Model is planned separately (repo `cvm-induced-gravity`).

**v0.7 → v0.8 (Claude, draft 2026-12-06; Codex review requested).**
- Adds Section 12 (EX-GC84–121 and the EX-GC122 design).
- Sections 12–14 renumbered 13–15 (references in older revision entries keep the old numbers).
- Updates the header, attribution line (now "our construction", including the CVM), abstract, principal findings, evolution diagram, construction table, status, research direction and study index.
- Sections 1–11 are otherwise unchanged from v0.7.

**v0.8 revision after Codex's review (Claude, 2026-12-06; `review/Model_Gc_white_paper_v0.8_codex_review.md`).**
- Abstract, principal findings, Sections 12.5–12.8 and 14: the near-GR tensor numbers are stated as properties of the subtracted (two-derivative) response, next to the raw uniform tensor term (Π(0)/F(0) ≈ 0.053); "no ghost" qualified as a fitted one-polarisation check below threshold.
- Section 12.5: the 0.53% gauge figure restated as the diagonal g†Hg of three vector strains, with GC118's full ten-component test as the complementary result; "every deviation falls fourfold" narrowed to K₊, K_N and the 2K₊/K_N deficit.
- Section 12.6: GC115's Weyl-coefficient attribution separated from the unconverged direct pole check.
- Section 12.7: GC120 stated as a continuum coefficient match; GC121's limits added (tensor artefact survives fixed volume; a global count does not fix Λ; conditions for the CDT analogy).
- Section 12.9 and 15: the GC122 sequence (1a engine, 1b propagator-coupled source, Stage 2 matter-only after a 2 + 1 D G_ind calibration), the Stage 1a result, the corrected published transition (6.64, not 6.24), and a focused 4D check of the raw uniform term.
- Appendix B extended through GC122.

**v0.6 → v0.7 (Codex, draft 2026-12-02).** Adds Sections 11.8–11.10 and Figure 12, extends the study index through GC83, and updates the abstract, notation, findings, construction map, evidence limits and research direction. Distinguishes free-packet crossings from the moving-knot weak-field extrapolation, the two reference-knot source laws, and finite-window stress averaging from established long-time cancellation. Records the approved GC84 design separately from completed measurements.

**v0.5 → v0.6 (Claude; draft 2026-11-28, review pending):**
- New Section 10.9 on the ChatGPT hypergraph explorations EX-GC35P–X.
- New Section 11 on gravity as event counting (EX-GC36–67).
- Abstract, principal findings and notation extended; "not Chain Theory" added to the attribution statement.
- Sections renumbered (evolution 12, status 13, direction 14). The evolution diagram, status and direction sections
  are updated.
- Section 11.7's EX-GC67 paragraph restated after Codex's 67 review (the change between grids is shared, not the
  whole offset; the weighted rule's fine-grid value is unmeasured; same-window V² departure −0.0044).
- Section 11.7 extended with EX-GC68 and EX-GC69.
- Revised after Codex's v0.6 review (`review/Model_Gc_white_paper_v0.6_codex_review.md`):
  - the abstract is rewritten to stand alone;
  - 37B now states the bending ratio together with the absolute 9.6% excess;
  - 51's observables are separated;
  - the frame-dragging claim is restricted to 61's one-way axial test, with its failures;
  - "removes the preferred frame" and "fixes the nonlinear error" are replaced by the measured results;
  - 4.26 is described as a compensating multiplier;
  - 62's formula is limited to D > 2;
  - explicit entanglement failure mechanisms are given (39A, 40C);
  - a constructions table is added (Section 12), Figure 11 is added, and PS and hybrid/PS are defined;
  - the Appendix A links are fixed.
- Appendix A extended with EX-GC35P–68; Appendix B lists the EX-GC36–67 deviations; references added.

Frozen revision 7 completes the v0.5 record through GC35O. It preserves the exploratory verdicts and their separate PI closure status.

Revision 6 adds GC35J/K and records the PI closure of GC35A–K. Scientific gate outcomes are retained.

Revision 5 adds GC35H/I, retains the GC35G gate outcome, and distinguishes local event rates from the non-local projected benchmark.

Revision 4 adds the exploratory GC35A–G record and the projected Y1 recipe. It separates free evolution from projected evolution and fixed-graph scheduling from competing rewrite matches.

Revision 3 incorporates EX-GC34F–Z, preserves the original 34E instability result, and records the PI's decision to use staggered Y1 as an approximate reference. Earlier changes from v0.1 follow.
- New title and subtitle; abstract separates demonstrated, imposed and interpretive statements.
- New "Principal findings" table.
- Field written as G∞ − S/(4π D_G r); S for consumption, M_i reserved for inertial mass.
- MG195 described as an inverse-square drift law (v ∝ 1/d²), not gravitational acceleration; P3 UNRESOLVED kept
  explicit.
- EX-GC16 described as a universal recoil response per unit of imposed inertia, with particles held stationary.
- Section 5 renamed, with a table separating classical topology from quantum spin and statistics.
- EX-GC02 credited with an effective inertial response from internal dynamics; EX-GC24A stated as a conditional
  negative, with coasting times 0.0433 and 0.00217 compared with the 20-unit EX-GC23 runs.
- Section 7 separates what EX-GC25 demonstrated from what it did not; universal energy coupling labelled a design
  principle.
- Figures added: 1 (Model G vs Gc), 2 (MG195), 3a (belt trick), 3b (new: EX-GC13 loop classes), 4 (topological particle,
  conceptual), 5 (new: coasting times). New figures are generated from committed records by `src/whitepaper_figures.py`.
- Research-evolution diagram added (Section 8).
- Single EX-GC26 proposal replaced by a seven-step gated sequence (Section 10).

**v0.2 → v0.3 (second ChatGPT review, endorsed by the PI):**
- Section 1: the absence of long-range gravity in Model G attributed to bulk-reaction screening (the broadened-core
  variant had a net deficit but the same exponential tail), with the integral identity as a separate finding. The
  conserved-carrier requirement restricted to diffusion-based constructions.
- Figure 5 split into two panels; the different measures and units are named, and EX-GC25 is shown as fractional speed
  change against lattice spacing.
- Section 7 softened: the drag argument is restricted to the net-absorption mechanism studied; "lossless" replaced by
  "no persistent drag from a background frame"; causal invariance restoring frame independence labelled a hypothesis.
- Section 10: acceptance criteria for steps 1–3, with inertial mass measured independently of E₀/c².
- EX-GC16 weak-regime agreement corrected (double-rate type 1.8% high, within ±5.7%); MG195 P3 null floor exceeded every
  P3 prediction; EX-GC24A infinite-domain mass 0.265 separated from the finite-box coefficient 0.231.
- "Gravitational charge" replaced by "gravitational source strength"; Appendix A links each study's records.
- Reference to LaViolette's book completed (expanded 2nd edition, 2003; edition supplied by the PI).

**v0.3 → v0.4 (Claude; approved by the PI 2026-11-22):**
- New Section 8 on EX-GC26 (Skyrme–Nordström reference model), with Figures 6–9 taken from the study records.
- Abstract and principal findings extended with EX-GC26; Section 7 cross-references it.
- Sections renumbered: evolution diagram (9), status (10, updated), research direction (11, rewritten: the v0.3 gated
  sequence is reported as done, and new open directions are listed).
- Appendix A extended with EX-GC26A–F; Appendix B lists the EX-GC26 protocol deviations.

**v0.4 → v0.5 (Claude; draft 2026-11-23, review pending):**
- New Section 9 summarising the intermediate explorations EX-GC27–33 (mostly ChatGPT, all PI closed).
- New Section 10 on EX-GC34A–E (one shared lattice structure; light bending, Regge gravity, shift and waves), with
  Figure 10 generated from committed records by `src/whitepaper_figures_v05.py`.
- Abstract and principal findings extended; Sections renumbered (evolution 11, status 12, direction 13). The status
  section now lists the EX-GC34 results, and the direction section is rewritten.
- Appendix A extended with EX-GC27–34; Appendix B lists the EX-GC34 deviations.

**v0.5 draft → v0.5 revision 2 (Claude, 2026-11-23, after ChatGPT's review):**
- EX-GC34E: the growing vacuum (re-slicing) mode is reported, with a post hoc confirmation
  (`src/exgc34e_review_unstable.py`); "exactly two modes" and "linear GR on the lattice" withdrawn; Figure 10 gains
  panel (c).
- Abstract, principal findings, Sections 10.6, 11, 12 and 13 restated with the review's verdict: assigned shared
  metric, assigned lapse sourced by the matter Hamiltonian, a strong static benchmark, promising moving-source
  results, an unstable vacuum branch, and no knot-plus-geometry evolution from one action.
- Section 8.4: 2E₂ is the knot's scalar source, not its rest energy (E₂ + E₄).
- Section 9: the GC33A lapse identity narrowed to an integrated condition within its coupling framework.
- Sections 10.1–10.4: review caveats added (34A-r readout precision, 34B by-construction source, 34C as a conditional
  derivation, 34D P5 corrected: the packet was inside the window and the rays outside).
- Section 13 reordered: 34F becomes a stability study; origin of the coupling and an end-to-end stable benchmark next.

## References
- Arnowitt, R., Deser, S., Misner, C. W. (1962). The dynamics of general relativity. In L. Witten (ed.), Gravitation: An Introduction to Current Research. Wiley (arXiv:gr-qc/0405109).
- Bahr, B. and Dittrich, B. (2009). (Broken) gauge symmetries and constraints in Regge calculus. Class. Quantum Grav.
  26, 225011. arXiv:0905.1670.
- Belinfante, F. J. (1940). On the current and the density of the electric charge, the energy, the linear momentum and the angular momentum of arbitrary fields. Physica 7, 449.
- Bisognano, J. J., Wichmann, E. H. (1976). On the duality condition for quantum fields. J. Math. Phys. 17, 303.
- Cao, C., Carroll, S. M., Michalakis, S. (2017). Space from Hilbert space: recovering geometry from bulk entanglement. Phys. Rev. D 95, 024031 (arXiv:1606.08444).
- Derrick, G. H. (1964). Comments on nonlinear wave equations as models for elementary particles. J. Math. Phys. 5, 1252.
- DeWitt, B. S. (1967). Quantum theory of gravity. I. The canonical theory. Phys. Rev. 160, 1113.
- Fierz, M., Pauli, W. (1939). On relativistic wave equations for particles of arbitrary spin in an electromagnetic field. Proc. R. Soc. A 173, 211.
- Finkelstein, D., Rubinstein, J. (1968). Connection between spin, statistics, and kinks. J. Math. Phys. 9, 1762.
- Haisch, B., Rueda, A., Puthoff, H. E. (1994). Inertia as a zero-point-field Lorentz force. Phys. Rev. A 49, 678.
- Jacobson, T. (1995). Thermodynamics of spacetime: the Einstein equation of state. Phys. Rev. Lett. 75, 1260.
- Jacobson, T. (2016). Entanglement equilibrium and the Einstein equation. Phys. Rev. Lett. 116, 201101.
- LaViolette, P. A. (2003). Subquantum Kinetics: A Systems Approach to Physics and Cosmology (expanded 2nd ed.). Starlane Publications.
- Nordström, G. (1913). Zur Theorie der Gravitation vom Standpunkt des Relativitätsprinzips. Ann. Phys. 42, 533.
- Regge, T. (1961). General relativity without coordinates. Nuovo Cimento 19, 558.
- Roček, M., Williams, R. M. (1981). Quantum Regge calculus. Phys. Lett. B 104, 31.
- Rueda, A., Haisch, B. (1998). Contribution to inertial mass by reaction of the vacuum to accelerated motion. Found. Phys. 28, 1057 (arXiv:physics/9802031).
- Sakharov, A. D. (1967). Vacuum quantum fluctuations in curved space and the theory of gravitation. Sov. Phys. Dokl. 12, 1040.
- Skyrme, T. H. R. (1961). A non-linear field theory. Proc. R. Soc. A 260, 127.
- von Laue, M. (1911). Zur Dynamik der Relativitätstheorie. Ann. Phys. 35, 524.
- Pauli, W., Villars, F. (1949). On the invariant regularization in relativistic quantum theory. Rev. Mod. Phys. 21, 434.
- Will, C. M. (2014). The confrontation between general relativity and experiment. Living Rev. Relativ. 17, 4.
- Wilson, K. G. (1974). Confinement of quarks. Phys. Rev. D 10, 2445.
- Wolfram, S. (2020). A Class of Models with the Potential to Represent Fundamental Physics. Complex Systems 29, 107.
