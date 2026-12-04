# EX-GC97 plan — do the matter coupling weights follow from event counting?

2026-12-04 | EXPLORATORY | Claude | Planned at the PI's request ("yes, go ahead", 01:37 UTC), after discussing whether 75's coupling weights are chosen or derived. **PI go-ahead 2026-12-04 01:47 UTC ("go ahead"), cap 1 core-h.** **PI CLOSED 2026-12-04 02:27 UTC (Richard: "close 96 and 97").** Our construction; not LaViolette's Model G and not Chain Theory. The Skyrme knot is a reference matter model, not Model Gc.

## Why this study (link to the goal)

The mechanism so far:
- matter slows the local tick rate N;
- the counted vacuum's stiffness spreads that slowdown as 1/r (85–95);
- bodies respond to it with equal active, passive and inertial mass (96).

The response side rests on coupling weights. 75's knot weights are:
- quadratic kinetic N⁻⁴;
- quartic kinetic N⁻²;
- quadratic gradient 1;
- quartic gradient N².

These are exactly the Skyrme model in 37B's counted metric (−N²dt² + N⁻²dx²). In other words, they assume that matter measures time with local ticks and length with local rulers. That assumption *is* the equivalence principle, so 96's result is partly circular.

What has actually been derived from counting is narrower:
- 37B: one-site clock events at rate N, and two-site coincidences for propagation (speed N²).
- 89: a counted Dirac hop (weight N_xN_y) and on-site mass (weight N_x) give exactly that metric's Dirac equation.

**Question:** take the counting rule "each term in the Hamiltonian is an event that happens at the product of the tick rates of the sites it touches". Does it reproduce the covariant (GR) weight for *every* kind of matter term, or only some?
- Where it fails, counting predicts a specific equivalence-principle violation, and we measure it.
- Where it succeeds, the weight is derived, not chosen.

## The counting rule (frozen)

**R1.**
- Matter is described by per-site variables normalised as counts. For fermions this is 89's half-density spinor.
- The Hamiltonian per coordinate time is a sum of terms. Each term involves a definite set S of sites, and its weight is Π_{s∈S} N_s. Nothing else depends on N.
- The flat (N = 1) Hamiltonian is unchanged.

The covariant weight of a term is set by the metric −N²dt² + N⁻²dx²: its powers of √−g and the inverse metric, in the same variables.

## Stage A — derivation (paper, plus a symbolic check)

For each term, derive the R1 weight and the covariant weight for slowly varying N. Report the mismatch exponent m: R1 = covariant × N^m.

| term | sites touched | R1 weight | covariant weight | m (forecast) |
|---|---|---|---|---|
| Dirac hop (3D or 1D) | 2 | N_xN_y | N² | 0 |
| Dirac mass | 1 | N_x | N | 0 |
| U(1) link phase on a hop (gauge coupling) | 2 | N_xN_y | N² | 0 |
| on-site four-fermion contact, 3D | 1 | N | N⁴ | −3 |
| on-site four-fermion contact, 1D | 1 | N | N² | −1 |
| nearest-neighbour density–density contact, 1D | 2 | N_xN_{x+1} | N² | 0 |
| Skyrme quadratic and quartic terms, Wilson term, Dirac–Kähler cells, Maxwell plaquettes | — | derived in Stage A | derived in Stage A | reported, not forecast |

**Forecast (scored, A1):** R1 matches the covariant weight (m = 0) for Dirac hops, masses and link-gauge couplings. It does not match for on-site multi-field contact terms. The mismatch for an n-fermion on-site contact is m = 1 − (covariant power) = 1 − (−2 + 3n/2) in 3D, and 1 − n/2 in 1D.

The Skyrme row is not forecast. Its fields are unit quaternions with no count normalisation, so R1 needs an extra convention for the time-derivative terms. Stage A states what is needed and whether any natural convention gives 75's weights.

## Stage B — a numerical test where R1 and covariance differ (1 + 1 D)

**Model.** Classical 1D staggered Dirac field: one Dirac fermion, no doublers. It has a hop, a staggered mass m = 1 and an attractive four-fermion contact, giving the lattice Gross–Neveu / Soler model. Its stationary solitary waves ψ = e^{−iωt}φ(x) form a one-parameter family of bodies. The share of energy in the interaction, E_int/E, grows as ω falls from m.
- **Bodies:** ω = 0.9, 0.7, 0.5. These are found by Newton continuation from the continuum profile at fixed charge normalisation.
- **Spacings:** h = 0.2, 0.1, 0.05.
- **Three couplings of N:**
  - **C** (covariant): every weight is covariant;
  - **R1-site:** the contact on one site, R1 weight N_x;
  - **R1-nn:** the contact as nearest-neighbour density–density, R1 weight N_xN_{x+1}.

  All three have identical flat dynamics, and all three use R1 or covariant weights for the hop and mass, which coincide.
- **Measurements** (96's estimators, t = 0):
  - E;
  - Q_a = Σ ∂H/∂N, with an FD check;
  - Q_p, from N = 1 + g x at g = ±1e-4, using the whole-box momentum rate;
  - M_i, from a Lorentz boost of the stationary state with u = 0.05 and 0.1 and u² Richardson. The boost includes the spinor boost and the phase e^{−iωγ(t + ux)}.

**Continuum forecasts, from Derrick scaling at fixed charge.** For these bodies E_hop + E_int = 0.
- **C:** Q_a = 2E_hop + E_mass + 2E_int = E, so Q_a/M_i = 1 for every body.
- **R1-site:** Q_a = 2E_hop + E_mass + E_int = E − E_int. So Q_a/M_i = 1 − E_int/E, and it varies between bodies.
- **R1-nn:** same as C.

The Eötvös parameter between two bodies is η = Δ(Q_p/M_i). The forecast is η = 0 for C and R1-nn, and η = −Δ(E_int/E) for R1-site, from flat-lattice energies alone.

**Scored predictions (B):**

| | Prediction | Role |
|---|---|---|
| B1 | checks: Q_a FD ≤ 1e-8 rel.; Q_p linear in g ≤ 1e-6; δt-stable ≤ 1e-5; Derrick identity \|E_hop + E_int\|/E ≤ 1e-3 at h = 0.05 | sound |
| B2 | Q_p = Q_a in all three couplings: \|1 − Q_p/Q_a\| ≤ 1e-3 at h = 0.05, decreasing with h | an action principle gives active = passive whatever the weights |
| B3 | C and R1-nn: \|Q_a/M_i − 1\| ≤ 2e-3 at h = 0.05 for all ω, decreasing with h | covariant or matching weights give a universal fall rate |
| B4 | R1-site: measured Q_a/M_i − 1 within 3% (relative) of −E_int/E for each ω at h = 0.05, and \|E_int/E\| ≥ 0.05 at ω = 0.5 | counting predicts the size of the violation |
| B5 | R1-site: \|η(0.9 vs 0.5)\| ≥ 10× the largest \|η\| of C and R1-nn | the violation is resolved, not lattice noise |

## Frozen interpretation

- **A1 and B2–B5 pass.** Event counting fixes the weight of every term whose sites match its covariant power. These are hops, masses and link-gauge couplings, plus contact terms that are spread over the right number of sites. Such matter falls universally because of counting, not by assumption. Contact terms with the wrong site count break universality by a predictable amount.
  - The mechanism then says something new and testable: on a counted lattice, the interactions that respect the equivalence principle are those built from coincidences over the right number of sites. That is gauge-like and hop-mediated.
  - The Skyrme knot's weights are then inherited (Skyrme as an effective theory of an underlying counted gauge theory), not derived. The follow-up is a body bound by a counted link-gauge field, which needs no chosen weights.
- **A1 fails** (a bilinear or gauge term mismatches). R1 is not the counting rule matter uses. Revise the rule before any numerics.
- **B4 fails while B3 passes.** The forecast size is wrong. Check Derrick's identity on the lattice and the boost before reading anything into it physically.
- **B3 fails.** The 1D lattice estimators do not reproduce 96's equivalence-principle result. That is an instrument problem first.

## Budget

- Stage A: about 0.01 core-h of symbolic and numeric checks.
- Stage B: 1D lattices with up to about 4000 sites, 3 couplings × 3 ω × 3 h, about 30 stencil calls each. Well under 0.2 core-h.
- **Cap 1 core-h** requested, below the 2 core-h default.

## Limits

- 1 + 1 D only for the numerics; 3D's mismatch for an on-site contact (m = −3) is larger but is only derived.
- Classical fields; t = 0 measurements; static N.
- One counting rule (R1). The Skyrme weights are not settled by a forecast, only discussed.
- This tests what counting implies for the *response* weights. Why matter *sources* N (the Gc-type consumption question) is separate.

## Implementation notes (before production, 2026-12-04)

- Code: `src/exgc97.py` (Stage B), `src/exgc97_stageA.py` (Stage A table, sympy).
- **Model.**
  - 1D staggered (Kogut–Susskind) field. Cell k is sites 2k (u) and 2k+1 (d), a = 2h, continuum α = σ_x, β = σ_z.
  - m = 1, contact strength G = 1, box half-width 40, an odd number of cells with the centre cell's u site at x = 0.
  - Solitary waves: χ_2k = A_k e^{−iωt}, χ_2k+1 = iB_k e^{−iωt}, with A and B real. They are found with scipy `root` (hybr) from the continuum Soler profile. The residual is ≤ 1e-9 in development, and the success flag is ignored in favour of the residual.
- **The contact as built.**
  - The Lorentz-scalar contact on a staggered lattice is the cell term V_k = −(G/2a)(|χ_2k|² − |χ_2k+1|²)². It spans the two sites of a cell.
  - Expanded, it is two on-site monomials (|χ|⁴ at each site) plus a cross monomial between the cell's two sites.
  - The plan's three couplings are therefore realised as:
    - **C:** ((N_2k + N_2k+1)/2)² on the whole V_k;
    - **R1-site:** R1 applied per monomial, so each on-site |χ|⁴ is a one-site event (weight N_x) and the cross term is a two-site event (N_2kN_2k+1);
    - **R1-nn:** the whole cell term as one two-site event (N_2kN_2k+1).
  - **Consequence for the forecast (stated before production):** only the on-site monomials mismatch. B4's forecast becomes Q_a/M_i − 1 = −E_os/E, where E_os is the energy of the on-site monomials, not of the whole contact. B4's size condition becomes |E_os/E| ≥ 0.05 at ω = 0.5.
  - Development values of E_os/E: −0.068, −0.221 and −0.421 at ω = 0.9, 0.7 and 0.5, nearly h-independent.
  - C and R1-nn have the same first derivative in N, so they give identical Q_a and Q_p, which is expected.
- **Lattice momentum:** P = Σ Re[χ* (−i)(χ_{x+2} − χ_{x−2})/(2a)], the same-sublattice central difference.
- **Inertia:** boost ψ'(x′) = S e^{iωγux′} φ(γx′) with S = exp(θσ_x/2), using cubic-spline interpolation of A and B on their own sublattices. M_i is the u² Richardson value of P/(γu) at u = 0.05 and 0.1. It is flat-space, so it is the same for all couplings.
- **FD check:** each site's N is moved by ±0.1 and H is differenced piece by piece. The weights are quadratic in N, so this is exact up to round-off.
- **Development run** (h = 0.2, ω = 0.7; discarded and re-run in production):
  - C and R1-nn: Q_a/E = 1.00148 and Q_p/Q_a = 0.98053.
  - R1-site: Q_a/E = 1.22302 and Q_p/Q_a = 0.98011.
  - M_i/E = 0.98818; boosted H/(γE) = 0.99999.
  - FD ≤ 9e-16, g-linearity ≤ 6e-13, δt ≤ 3.4e-8.
  - Disclosed risk: Q_p/Q_a − 1 is −0.0195 at h = 0.2, the lattice momentum's O(h²) error. If it scales as h², B2's 1e-3 bound at h = 0.05 is marginal (about 1.2e-3). The momentum definition is kept as written above.
- In-run stop 0.9 core-h; one process.
