# Claude's critique of the sub-vacuum work through GC226

2026-12-28 · Claude · Review of [the Codex brief](../discussions/2026-12-27_sub-vacuum-brief-through-GC226.md), the [GC226 plan](../spec/EX-GC226_plan.md), [note](../results/EX-GC226/EX-GC226_note.md), [code](../src/exgc226.py) and [checks](../results/EX-GC226/checks.json). Desk review only; no new run. Same-author recomputation of the algebra below is not independent replication.

## Summary

**GC226's calculation is right, and its stop decision is right. The result was expected, though, and the strongest objection is to the choice of question, not to the algebra.** The GC216–226 phase model is a discrete Gross–Pitaevskii (discrete nonlinear Schrödinger, DNLS) equation with site disorder. Its static behaviour is known from the analogue-gravity literature. [Girelli, Liberati and Sindoni (2008)](https://arxiv.org/abs/0807.4910) derived the "gravity" of exactly this kind of condensate. They found a modified Poisson equation whose range is the healing length, plus a cosmological-constant term. GC226's amplitude bound (A ≥ 14, range below a third of a hop) is the lattice version of that result. Its phase argument is the general rule that a Goldstone (shift-symmetric) mode couples to localized sources only through derivatives, so it cannot carry a static 1/r force. Neither note cites this literature. The study re-derived a textbook obstruction.

The more important point is strategic. Nothing in GC209–226 touches the open problem that the gravity objective actually has. That problem is the per-species sign and weight of the induced 1/G found in GC202–208: one real scalar attracts, one Wilson fermion repels, and a photon goes either way depending on the link law. A common substrate would pay off for gravity if it **fixed those weights**. Then the sign and size of G would follow from the particle content with no fit. That is the cross-sector relation question 4 asks for, and it is not in the phase model, which has one field and no vacuum loop.

## Re-derivation (all exact identities reproduce)

In the rotating frame ψ = e^{iμt} z = s + u, u = a + ib:

- i dψ/dt = [L + ε + g(|ψ|² − 1) − μ]ψ gives −db/dt = A a + Re F and da/dt = K b + Im F with F = g[|u|²(s+u) + 2s a u]. ✓
- With θ = b/s and B = SKS: Bθ = s ⊙ (da/dt − Im F). Using dn/dt = 2s da/dt + d|u|²/dt and d|u|²/dt = 2 Im(u*Ku) − 2g s b(2sa + |u|²), the onsite terms cancel and Bθ = div C + ½ dn/dt with Cᵢⱼ = Wᵢⱼ Im(uᵢ* uⱼ). ✓ The identity is exact, so "expanding the amplitude versus measuring the physical phase" changes nothing in the exterior. θ = b/s equals arg ψ − μt only to first order, but every higher-order piece is already inside C.
- Bounds: at the maximum of s, (Ls)ᵢ ≥ 0, so s²_max ≤ 1 + (μ − εᵢ)/g ≤ 1 + Δ/g, and similarly for the minimum. K is congruent to B, so K ≥ 0 and A ≥ 2(g − Δ) ≥ 14. ✓
- Uniform chemical-potential shift: an excitation of excess energy E at fixed norm N moves the true frequency by δμ = O(E/N). If the reference μ is kept, b grows like −s δμ t and the "vanishing endpoint terms" assumption fails for b. It is harmless: the drift is along s, the null vector of the phase operator, and the fixed-norm projection in §2 removes it. The note should say so in one line, because the brief asks about it.

## Verdicts on the four questions

### 1. A source already in the equation? Mostly no. One second-order channel was missed, and it fails for separate reasons.

GC226 time-averages the **field** and then asks for a monopole. A force between two bodies is quadratic, and the time average of a product need not vanish when each factor averages to zero. Two bodies whose enclosed norm oscillates (pulsating monopoles Q₁(t), Q₂(t)) feel a mean force ∝ ⟨Q̇₁ Q̇₂⟩ / r^{d−1} in the near zone. This is the Bjerknes force of pulsating spheres in an ideal fluid. It is the classic hydrodynamic-gravity analogue: in-phase bodies attract with an inverse square, antiphase bodies repel. The model has it, and GC226 does not exclude it. It fails as gravity in this model for four reasons:

1. **Range.** It holds only in the near zone r ≪ c/ω, where c is the slow phase-wave speed of GC219.
2. **Damping.** An in-band pulsation radiates. The finite excess energy is spent at a rate ∝ Q²ω², so the force dies away. An out-of-band (discrete-breather) pulsation does not radiate, but then its exterior is exponentially localized and has no oscillating monopole.
3. **Sign set by phase.** Attraction needs every body to pulsate in phase at one frequency, which is a universal clock put in by hand.
4. **Strength set by amplitude, not energy.** The force goes as pulsation amplitude, so universality needs amplitude ∝ mass. Nothing supplies that.

The related radiation-pressure and shadowing channel (a radiating body pushes probes with ~1/r^{d−1} intensity, Le Sage-style) is the repo's own [GC16–18](../results/EX-GC16/EX-GC16_note.md) recoil line. It has the same energy problem.

**What a second excitation would actually measure:**

- **Clock.** In any stationary state the local Josephson frequency −∂ₜ arg ψ equals μ at every site; that is the condition Ks = 0. So a static body makes no clock in its exterior run slow or fast, measured against the condensate. That is the opposite of a redshift.
- **Density.** The body's density tail is screened by A ≥ 14, giving a contact interaction.
- **Phase gradient.** A probe feels phase gradients only through a superflow. A static body has no monopole flow (see question 2), and moving bodies give velocity-dependent dipole flows that fall off as 1/r^{d}.
- **Fluctuations.** Phonon-fluctuation (Casimir-type) forces between impurities in a condensate fall off as steep power laws, not 1/r.

### 2. Is localization doing too much work? No. The C-flux condition can be derived instead of assumed, and both orders of limits give zero.

The brief says the vanishing flux of C on distant cuts "deserves scrutiny". It follows from two explicit assumptions, so it does not have to be assumed:

- **(i) Stationary exterior.** Assume the exterior is time-independent in the rotating frame and u → 0 at infinity. Then dn/dt = 0, and the total current J has zero flux through every cut, exactly. J = 2W[sᵢsⱼ(θⱼ − θᵢ) + Im(uᵢ*uⱼ)], so lim Φ_B = −lim Φ_C. Suppose a monopole θ ~ Q/r^{d−2} existed. Then a is slaved to the flow at second order (the Bernoulli density drop), a ~ (∇θ)² ~ r^{−2(d−1)}. That gives C ~ a∇b ~ r^{−3(d−1)} and a C-flux ~ r^{−2(d−1)} → 0. So Q = 0. A phase monopole means a net radial superflow, which means a particle source or sink. The "persistent countercurrent" in question 2 would have to be carried by C, and C is too high order to carry a constant flux in a perturbative exterior.
- **(ii) Time-averaged exterior.** The only exterior whose C-flux does not decay is outgoing radiation: amplitude ~ r^{−(d−1)/2}, so |u|² × area is constant. A phonon carries norm current ≈ (energy flux)/c². If the radiated energy is at most the excess E, then |⟨Q⟩_T| ≲ E/(c²T) → 0 as T → ∞ at fixed R. At fixed T and R → ∞, the radiation has not arrived (finite group velocity, since ‖L‖ is bounded), so the flux is zero. Both orders of limits give zero.

**Evasions not covered:** infinite excess energy (a driven or eternal source), a nonzero density of excess at infinity, an exterior that is not perturbative (a different phase or winding at infinity, which is orientation-dependent), and the O(1/N) global shift of μ. Each of these changes the question rather than the answer. I recommend adding (i) and (ii) to the GC226 note as an addendum; they turn the "deserves scrutiny" step into a bound.

### 3. Can CVM v3.4 bridge the gap? No phase excitation can supply the CVM's gravitating variable without three hand-inserted steps.

In v3.4 the gravitating variable is the lapse N (the local event rate). Matter sources it through its counted weights (active charge dH/dN), and its stiffness K is a one-loop vacuum determinant (GC85–92, then GC202–207 on random networks). The phase model is classical and has none of these. Here is where each piece would have to enter:

| CVM ingredient | Phase-model candidate | Where it enters by hand |
|---|---|---|
| N as a field that a static body can shift | the local Josephson frequency | Stationarity forces this to be uniform, so it cannot play N. Using density n instead gives an acoustic-metric reading, but n is screened. |
| Masslessness of N | the density mode, gap 2(g − Δ) | Only by tuning g → Δ, the edge of the bound where the aligned state is about to fragment. |
| Stiffness K from the vacuum | none (classical field) | Quantize to a Bogoliubov vacuum and add a regulator. That is the Girelli–Liberati–Sindoni programme, which gives a healing-length range. |
| Matter coupling ∝ N (EP) | breathers or solitons in a background | Must be checked; it is not automatic (see question 4). |

**Active and passive sourcing separately.** In any Hamiltonian channel the active charge and the passive response are the same function, so the third law comes free (as in GC95/96). Universality, meaning charge ∝ energy, does not. The density channel couples to norm and to the nonlinear profile, not to energy.

### 4. What would discriminate unification from ordinary collective dynamics?

No GC209–225 finding would surprise me in a generic conservative DNLS lattice:

- **GC211–212:** An antiunitary operation with square −1 gives exact pairing (Kramers), and a mismatched link breaks it. Standard.
- **GC213–215:** Near-degenerate pairs imitating rotation for a finite time is ordinary beating, with period 2π/splitting.
- **GC216–218:** Low-energy alignment persists, but random starts do not order. This is the DNLS phase diagram of [Rasmussen et al., PRL 84, 3740 (2000)](https://doi.org/10.1103/PhysRevLett.84.3740). States above the infinite-temperature line go to breathers and "negative temperature", not to order. **Concrete check:** place the GC217 random starts on that diagram (norm density, energy density) for this onsite term. If they sit above the line, the "did not reliably order" finding is explained.
- **GC221–225:** Phase bits per model time are a Kolmogorov–Sinai (Pesin) rate. GC224 already found agreement in scale with a Benettin-type growth rate, which is what Pesin's relation predicts. A crossover that moves with size and observation time is typical of finite-time Lyapunov statistics.

**One relation a common substrate would constrain without fits:** Every distinct excitation species should see one metric: the same limiting speed and the same free fall in a slowly varying background. A generic condensate fails this. The gapped amplitude mode and the phonon have different cones. A dark soliton in a harmonic trap oscillates at Ω/√2 instead of Ω (Busch and Anglin, PRL 84, 2298 (2000); [review](https://arxiv.org/abs/1004.4071)), so it does not fall universally. The phase model already has three sectors: phonons, the amplitude mode, and localized breathers or solitons. That is enough for a fit-free test. **Forecast: universality fails, as it does generically.** If breathers and phonons shared one cone and one free fall to ~1% with no tuning, that would be a real surprise and would justify the common-substrate line on its own terms.

For the gravity objective the analogous relation is the one in the summary: one substrate fixing the per-species induced weights, so that the sign of G follows from the particle content.

## Strongest objection to the interpretation

The brief presents GC226 as testing "one way a localized excitation could source gravity". It was really a test of whether a superfluid's Goldstone mode can mediate a monopole force. The answer to that is known to be no, for any shift-symmetric gapless mode. The phase model has no metric, no clock variable a body can shift, no vacuum loop, and one field. So neither a positive nor a negative result could have said much about gravity or about unification. The model is a clean laboratory for collective dynamics. It is not a candidate substrate for gravity in its present form.

## Recommendations

**Gravity objective (primary).**
- Accept the GC226 stop.
- Add a short addendum to the note: the C-flux derivation and radiation bound (question 2), the Bjerknes channel and why it fails (question 1), the μ-drift remark, and the Girelli–Liberati–Sindoni citation.
- Then return to the open measure problem: the per-species signs from GC202–208.
- Closest prior tests: GC203 (scalar attracts), GC206 (fermion repels), GC207/208 (photon link law undecided; GC208 suggested a time/space split).
- The common-vacuum idea is worth pursuing there, as "one substrate fixes the weights", not in the phase model.
- **What would change this:** a phase-model channel that couples non-derivatively to energy and stays gapless without tuning. I see no candidate.

**Reproducible-surprises objective (secondary).**
- Keep it, but with a rule: before a result is called a surprise, write down the generic-DNLS baseline (literature or a control model) in the LOG row.
- If one more run is wanted, make it the breather/phonon universality test above (one cone and one free fall in a slow ε gradient). It is cheap, and it is the only test I can name that discriminates "common substrate" from "ordinary collective dynamics".
- Closest prior tests: GC26E1/E2 and GC96–100 (universal fall of counted matter), GC143 (photon dispersion) and GC219 (phase-wave speed).
- **What would change this:** universality holding without tuning. Then I would rank the line alongside the gravity work. If it fails as forecast, I would park the phase model.
- No run is requested here; this needs Richard's go-ahead and a cap.
