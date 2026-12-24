# EX-GC180 design note — why should geometry settle where the counted vacuum's action is stationary?

**PI CLOSED 2026-12-24 16:09 UTC ("close 180"; covers the design notes, T1, T2, R0, R0b, R0c, R0d and the entropy-route note).**

2026-12-24 · Claude, with Codex's comments folded in (shared by Richard, 13:36 UTC) · design note only, no runs ·
Counted-Vacuum Model (CVM), our construction.

**Central question (Codex's wording):** can the stationary action of the CVM vacuum emerge from the quantum
interactions of its microscopic elements, rather than being imposed as a fundamental law?

## 1. Short answer from what we already have

1. **Relaxation is ruled out as the rule.** The CVM's stationary geometry is a saddle, not a minimum. P17's flat
   static Hessian has 63 negative and 63 positive directions at 64 layers, and GC179's homogeneous coefficient (−5.94 vs
   EH −6) has GR's conformal-factor sign. Any rule that *lowers* a cost (dissipative relaxation, Euclidean energy
   minimisation, maximising entropy at fixed energy) either lands somewhere else or runs off along the negative
   directions. So stationarity needs **interference** (a quantum sum over histories) or **conservative dynamics with the
   clock as a multiplier** (the GR constraint structure GC132 and GC179 measured). It cannot come from settling down.
2. **The CVM's action is already a quantum sum, but only over the matter.** Γ[g] = −Σ_f c_f ln det(D_f[g] + m_f) comes
   from integrating out the matter fields on a *fixed* substrate. If the substrate itself (events and their
   connections) is also summed over, the whole theory is one sum,

   Z = Σ_{histories H} μ(H) Π_f det(D_f[H] + m_f)^{c_f} × (matter sources),

   with **no gravity action anywhere**. The stationary geometry is then the semiclassical saddle of that sum. It wins
   when Γ is large compared with ħ. Γ for a region of size R scales as R²/ℓ_P², and in the CVM ℓ_P is set by the
   vacuum masses, i.e. by the substrate spacing (GC116, GC124). So **classical, stationary geometry is predicted only
   on scales well above a few substrate spacings, with fluctuations of relative size ~ ℓ_P/R.** That is Sakharov's
   induced gravity with the geometry made of events, which is Codex's combined candidate.
3. **What the saddle argument does not give for free** (Codex's caution): the measure μ, which histories are allowed,
   how the constraints are imposed, and stability. Sections 3 and 4 take these one at a time.

## 2. The candidates, side by side

| | Candidate | What sets the geometry | Why stationary? | What our records say |
|---|---|---|---|---|
| A | Geometry as a quantum variable | sum over metrics g with weight e^{iΓ[g]} | semiclassical saddle | right idea, but "sum over metrics" needs a gauge-fixed measure; the conformal mode makes the Euclidean version unbounded (P17) |
| B | Geometry is the event counts | order + number of events (37B, 128; causal-set kinematics) | not addressed: kinematics only | counts give the metric (37B, 41A, 128); causal sets show order + number encode geometry but **do not fix dynamics** |
| **C** | **Quantum events and connections** (A + B, Codex) | sum over event histories H, weight μ(H) Π det^{c} | saddle of the history sum | relabelling invariance of intrinsic random substrates (GC133, 137, 141) means the sum is over geometries with no coordinate overcounting: the measure problem of A is largely solved by construction |
| D | Reversible local rule (Codex) | each element updates with its neighbours by one rule | classical limit of a unitary (or symplectic) rule | GC174W: connectivity alone gives no conservative update law, so the rule must carry its own amplitude or phase per event |
| E | Entropy / equilibrium | stationarity of an entropy functional | thermodynamic | GC38A/39A ambiguous, GC40 k_B not constant, GC120 matched 1/4G only as a coefficient, GC159 open; and section 1.1: extremising entropy has the same saddle problem. Low priority |

**How C and D fit together.** In a spacetime substrate, "how geometry changes" means "which history is selected",
because events are already spacetime points; nothing moves *in* time. A local reversible rule is then the **local form of
the history sum**: a transfer matrix (unitary in real time) from one layer of events to the next, or one growth step of a
causal set. In the classical limit of such a rule, with no bare action for the substrate, the geometry obeys δΓ = 0,
constraints included, because the clock and shift enter as multipliers (Born–Oppenheimer: matter fast, geometry slow,
the geometry moving on the matter's vacuum action). So D is how C would actually be built, not a rival to it.
The working candidate is **C written as D**.

## 3. What C needs, and the earlier failures it must survive

1. **Measure μ.** The natural choice is Poisson sprinkling at fixed count, which is number = volume (GC121, GC128).
   That makes the sum unimodular (Λ an integration constant, as in GC179). Open: whether the connections (Delaunay
   vs causal links) are summed independently or follow from the points; GC174T/U/W found the connection choice is
   not innocent.
2. **Constraints: don't fix the foliation.** GC122 is the warning. Fixed-time CDT at lapse 1 did not impose the
   Hamiltonian constraint, so the deficit around a mass did not track the induced G (B3 ratio 1.01 vs 5.74 forecast).
   In C the clock and shift must be summed, not fixed. That means a history sum with **no preferred slicing**, i.e.
   causal-set-like order, or CDT with the slicing itself summed. This repeats the conclusion of
   [EX-GC122_constraint_design.md](EX-GC122_constraint_design.md) (option 2: sum the local lapse, as in locally causal
   DT), which the PI stopped on 2026-12-08 because it needed a new engine. What is different here: an intrinsic random
   point sum has no foliation to remove, so no new move set is needed in the Euclidean version. The real-time version
   still needs causal order (a causal set), and its cost should be weighed the same way.
3. **Euclidean vs real time.** With ±m doublets (GC178) every determinant is positive, so Π det^{c_f} > 0 for any real
   weights c_f. A Euclidean history sum is therefore **sign-free and can be sampled**. But the weight grows along the
   conformal-like directions P17 found, so the Euclidean ensemble is expected to collapse (clumping, like dynamical
   triangulations' crumpled phase). A Euclidean sum is a diagnostic. The mechanism has to be the real-time
   (interference) version, which has a sign problem at any useful size.
4. **Stability.** GC132/135: on a labelled lattice the would-be constraints grow (0.18 c k). The random intrinsic
   substrate removes the cause (relabelling residual ≤ 1.3e-8, GC141), but no real-time stability has been measured.
5. **Matter content.** The weight needs the full regulated vacuum (PV or the GC174X independent bosons) for G to be
   positive and finite. GC174Y showed the event-centred construction gets the sign but fails one G. C inherits
   whichever vacuum is used.

## 4. Candidate tests, cheapest first

- **T1 — Where does the saddle win? (desk, ~0 core-h).** From the committed GC129/GC132/P17 Hessians, compute the
  fluctuation width of each geometric mode in ħ units (1/√|eigenvalue| per mode) and compare it with the response to a
  unit source. Output: ℓ_P in substrate spacings for construction A, and the scale above which a stationary geometry
  is a good approximation. Forecast: a few spacings (G ~ a² from GC116). This puts the claim in section 1.2 on numbers.
- **T2 — Euclidean go/no-go (small run, ~2–4 core-h, needs its own plan).** On a 2+1D intrinsic random substrate
  (GC139/140 engine), Metropolis-sample point positions at fixed count with the positive weight Π det^{c} (doublet
  fermions + PV). Forecast: the ensemble clumps along conformal directions within a few sweeps unless the total count
  constraint holds it. Either outcome is informative. If it clumps, the Euclidean route is closed and real time is
  required. If it doesn't, it gives the first sampled "geometry from the matter determinant alone" without a foliation,
  to compare with GC122.
- **T3 — Real-time toy (design only for now).** The smallest real-time history sum where the constraint can be checked:
  a homogeneous count per layer N_t with the CVM's homogeneous amplitude (GC179 coefficients) and the lapse summed.
  Check that the stationary-phase history is Friedmann. Mostly textbook, so only worth doing as the first step of a
  real-time causal-set growth model.
- **Deferred:** a full Lorentzian causal-set growth rule with amplitude e^{iΓ}. This is the real target, but it needs
  T1/T2 and a sign-problem strategy (complex contour or small-set exact sums) first.

## 5. Recommendation

Do **T1** next (desk, numbers for the saddle-dominance scale). Then decide on **T2** with a frozen plan and cap. Keep
Bianchi I and the entropy route deferred. Codex's framing stays the headline: the stationary action should come out of
the sum over event histories, so that geometry is not given a law of its own.

## Prior-work check

- Question: can stationarity of the CVM action arise from a quantum (or reversible) rule for the events themselves?
- Searches run (`build_catalog.py --search`): constraint; Hessian; CDT; causal; entanglement; equilibrium; sourcing;
  Friedmann; relabelling; "path integral" (no hits); saddle (P22); plus grep of results/spec/archive for "saddle",
  "path integral", "sum over histories" (GC122 constraint design, GC127, GC159 P12-P23).
- Closest earlier studies: GC122 constraint design (sum the local lapse via locally causal DT; stopped by PI
  2026-12-08 on cost); GC122 (CDT + PV fermions, no gravity action: vacuum stiffens geometry 14x, deficit does not
  track G at fixed T); GC37B/128 (counts give the metric); GC133/137/141 (intrinsic random substrate is relabelling
  invariant); P17 (static Hessian is a saddle); GC179 (homogeneous sector = EH, Friedmann); GC174W (connectivity
  gives no conservative update); GC38/39A/120/159 (entropy routes, ambiguous).
- What is new: treating the substrate as summed with the matter determinant as its only weight, without a foliation;
  the saddle-vs-relaxation argument; T1's saddle-dominance scale.
- Could existing data answer it? Partly (T1 from committed Hessians; T2 needs a run).
- Would the result change our direction? Yes: T2 decides Euclidean vs real-time routes for the mechanism.
- Class: discovery (design). Recommendation: T1 now, T2 after a plan and go-ahead.
