# EX-GC180 real-time design — what kind of real-time history sum could make geometry stationary?

**PI CLOSED 2026-12-24 16:09 UTC ("close 180"; covers the design notes, T1, T2, R0, R0b, R0c, R0d and the entropy-route note).**

2026-12-24 · Claude · design note, no runs · Counted-Vacuum Model (CVM), our construction. Follows
[EX-GC180_design.md](EX-GC180_design.md), T1 ([note](../results/EX-GC180/EX-GC180_T1_note.md)) and T2
([note](../results/EX-GC180/EX-GC180_T2_note.md)). Richard chose this direction on a decision card (14:03 UTC).

## 1. Where we are

- T1: if the substrate is summed with the matter determinant as its only weight, the stationary geometry dominates on
  scales ≳ 1/μ ≈ 1.7 ℓ_P, where fluctuations go as 0.8 ℓ_P/R (tensor sector).
- T2: a Euclidean version of that sum cannot work. The conformal directions have negative cost, so flat space is not
  its most likely configuration.
- So the sum must be real-time (interference), or causally restricted so that its Wick rotation is well defined.

## 2. A first constraint on the real-time rule: geometry cannot be a slow variable over an adiabatic matter vacuum

The most natural "reversible local rule" would be a Hamiltonian one. A spatial substrate evolves in time, the matter
sits in its instantaneous ground state, and the geometry moves on the effective Lagrangian this induces
(Born–Oppenheimer). That cannot give GR:

- Standard adiabatic perturbation theory gives L_eff = −E₀(g) + ½ M_ab(g) ġ_a ġ_b with
  **M_ab = 2 Σ_n ⟨0|∂_a H|n⟩⟨n|∂_b H|0⟩ / (E_n − E₀)³, which is positive definite** (a sum of squares, for a gapped,
  real Hamiltonian, so there is no Berry term).
- GR's kinetic metric for geometry (the DeWitt supermetric) is **indefinite**. The scale factor has the wrong-sign
  kinetic term −6ȧ² (GC179), and that sign is what forces a box of matter to expand.
- **The record agrees.** GC102 computed exactly this inertia for the clock in a space-only counted sea and found the
  normal sign, "opposite to GR" (κ_t ≥ 0 at every wavelength and mass). The 4D Euclidean sea, where time is counted
  like space, instead gives GR's structure (GC132: clock stiffness ≤ 0.13%; GC179: −5.94 vs −6).
- **Conclusion.** The rule must build **spacetime events**, with time counted like space. It cannot step a spatial
  geometry forward with the matter following adiabatically. Codex's reversible local rule therefore has to be a rule
  for adding or linking events (a growth or transfer step on spacetime), not a Hamiltonian flow of spatial cells.
  The GR sign comes from treating time like space, not from adiabatic dynamics.

Caveat: this argument assumes the matter stays in its adiabatic ground state and the geometry enters only through H. A
lapse or measure factor multiplying H, or non-adiabatic pair creation, is outside it. Test R0 below checks the sign
directly for the scale (volume) direction.

## 3. Candidate real-time sums

| | Route | Constraint handling | Sign problem | Engine | Precedent |
|---|---|---|---|---|---|
| R1 | **CDT-type causal sum with counted matter, summed time extent** | summing T imposes the *integrated* Hamiltonian constraint: in the homogeneous sector that is Friedmann (GC179) | none (causal Wick rotation, positive doublet weight) | exists: GC122 2+1 CDT + PV fermions | GC122 Stage 2 ran at fixed T: vacuum stiffened geometry 14x continuum; deficit did not track G (constraint not imposed); sampler gate failed |
| R2 | Locally causal DT (no global foliation) | local lapse summed: imposes the local constraint | none (as R1) | new engine (several sessions) | GC122 constraint design option 2; stopped by PI 2026-12-08 on cost |
| R3 | Causal set with amplitude e^{iΓ} | no foliation at all; order + number = geometry (37B, 128) | severe (complex weights); only tiny sets exactly | none; matter determinant on causal sets not built | causal-set kinematics only; CSG dynamics classical |
| R4 | Hamiltonian / Born–Oppenheimer spatial substrate | lapse as multiplier by hand | none | GC102-type | ruled out by section 2 (positive inertia) |

## 4. Proposed tests, cheapest first

- **R0 — confirm section 2 for the volume direction (desk, ≤ 0.1 core-h, GC102 code).** Compute the adiabatic inertia
  of a uniform spatial scale change in the space-only counted sea, at m 0.1/0.2/0.5. Forecast: positive at every mass,
  so the Hamiltonian route gives the scale factor the opposite sign to GR. This turns section 2 from an argument
  into a measured statement. It is small and uses an existing, validated engine.
- **R1 — sum over the time extent on the GC122 engine (PC, its own plan and cap).** Add a fugacity per time slice and
  let T vary, with the counted PV fermions and no gravity action, as in GC122 Stage 2. Two forecasts:
  1. the volume profile follows the induced minisuperspace action, now including its time stiffness;
  2. adding counted dust shifts the mean slice volume and the time extent the way the integrated (Friedmann)
     constraint requires.
  GC122 Stage 2 cost about 52 PC core-h at fixed T, so R1 is a serious PC run. Its sampler problems (gate B5) must be
  fixed first.
- **Deferred:** R2 (new engine; PI stopped it before) and R3 (sign problem). Revisit R3 only if R1 shows the
  constraint works in the homogeneous sector but the foliation is the obstacle locally.

## 5. Recommendation

Do **R0** next. It is small, uses an existing validated engine, and it settles which kind of rule is allowed (spacetime
growth, not spatial evolution). Then write the R1 plan with a realistic PC cap if you want the first causal-sum test.

## Prior-work check

- Question: which real-time history sum can make the CVM's stationary geometry dominant, with GR's constraint signs?
- Searches run: CDT; causal; constraint; Hamiltonian; adiabatic (no catalog hits; grep finds GC102, and P12/P13 use an
  adiabatic mode for a different purpose); "time stiffness"; lapse; plus the GC122 constraint design and stage notes.
- Closest earlier studies: GC102 (space-only sea: clock time stiffness of the normal sign, opposite to GR); GC132
  (4D sea: clock is a constraint); GC122 Stage 2 (CDT + PV fermions at fixed T: no constraint, sampler failure);
  GC122 constraint design (sum the lapse; LCDT stopped on cost); GC179 (−6 conformal sign gives Friedmann).
- What is new: the Born–Oppenheimer positivity argument that excludes spatial-Hamiltonian rules; R0 (scale-direction
  sign); R1 (summed time extent with counted matter).
- Could existing data answer it? Partly: GC102 covers the clock, not the scale direction.
- Would the result change our direction? Yes: R0 fixes the class of allowed rules; R1 tests the constraint.
- Class: discovery (R0 small, R1 extension of GC122). Recommendation: R0 now; R1 after a plan and cap.

## Addendum 1 (2026-12-24, after R0): section 2 is wrong for the PV-weighted vacuum

R0 (`results/EX-GC180/EX-GC180_R0_note.md`) found the positivity argument holds per positive-norm flavour, but the
CVM vacuum includes PV partners with negative weights. The weighted scale-factor inertia is **negative**, equal to GR's
−(3/8πG)ȧ² with the tensor sector's G (lattice/continuum 1.03–1.12). R4 is therefore **not ruled out by sign**; the
open question moves to what microscopic counting supplies the PV partners' minus sign. Section 2 is kept as written
and superseded by this addendum.

## Addendum 2 (2026-12-24, after Codex review)

Addendum 1's reinstatement of R4 holds only for a formal PV-regulated action. With physical positive-norm degrees of
freedom and geometry as an external slow coordinate, the positivity obstruction of section 2 stands. Codex recommends
running neither R1 nor more homogeneous precision on these results. The open question is whether a constrained,
event-based rule realises the response with physical degrees of freedom. The one-flavour check (spacetime lattice, no
PV partners) tests whether the sign can come from a spacetime cutoff instead of PV weights.
