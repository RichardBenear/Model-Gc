# EX-GC122: imposing the Hamiltonian constraint in a counted 2+1 ensemble (paper design)

2026-12-06 | EXPLORATORY, paper design, no compute | Claude | Follows from the Stage 1b plan (`spec/EX-GC122_stage1b_plan.md`). That plan found that in a proper-time CDT sum, a static mass cannot change cell counts, because δ = 8πGM is the Hamiltonian constraint and a fixed-T sum does not impose it. This note asks how a counts-only ensemble could impose the constraint, and what each option would predict. CVM, our construction.

## What the constraint is, in counting terms

In the ADM form of 2+1 gravity, the lapse N multiplies the Hamiltonian constraint 𝓗 = 0, and the shift N^i multiplies the momentum constraints 𝓗_i = 0. A path integral over N (and N^i) imposes them. CDT fixes N = 1 and leaves N^i free (the gluing of neighbouring slices is summed over). So:
- **The momentum constraints are already imposed** by summing over gluings. That is the "flow" freedom of Finding 2.
- **The Hamiltonian constraint is not.** The CDT amplitude at fixed T is ⟨g′|e^(−TĤ)|g⟩, not the projector δ(Ĥ).

## Three ways to impose it

1. **Sum over time extent (proper-time integral).** Use G(g, g′) = ∫₀^∞ dT ⟨g′|e^(−TĤ)|g⟩ = ⟨g′|Ĥ⁻¹|g⟩, or ∫dT e^(iET) for a fixed-energy sector.
   - In counts this means a sum over the number of slices T, with a fugacity per slice. That fugacity is the "energy" E conjugate to T.
   - A particle's M then enters through E − M. The geometry, meaning the total deficit, must take up the difference. This is the standard proper-time/Feynman parametrisation, and it turns "clocks don't slow" into "the number of slices adjusts".
   - Problem: T is global. It imposes only the *integrated* constraint, which fixes total energy (the total deficit), not the local deficit at the particle. In 2+1 on a closed S², Gauss–Bonnet already fixes the total spatial curvature, so the integrated constraint may add nothing new for a static closed universe. **Prediction: insufficient on its own.**
2. **Local lapse as cell-count freedom.** Let the number of slices crossed by a timelike chain vary locally. Slabs would be allowed to "pinch", which gives a locally fewer-cell time direction near the mass. That is a local lapse.
   - Design Finding 1 says a free local rate count is screened by an entropic mass. It would be screened here too, unless the local lapse is a gauge direction: integrated over, not weighted.
   - In CDT language this means dropping the global foliation, i.e. *locally causal* DT, where slices are not globally synchronised (Jordan and Loll 2013, arXiv:1305.4582, and the 2+1 study arXiv:1307.5469; references not yet read in full).
   - **Prediction: this is the counting analogue of integrating over N(x).** It is the option that can impose the local constraint.
3. **Matter in the transfer matrix (fixed energy per slice).** Impose that the matter energy and the geometric "energy" of each slice match, by a weight δ(H_geom(slice) − M) per slab. That requires a lattice H_geom whose zero set is the constraint surface, and no such counted H_geom is known. **Not pursued.**

## Recommendation

- **Option 2 is the one that matches the GC122 thesis.** Rates are gauge, and the local lapse must be summed over rather than fixed.
- **It has an existing lattice framework.** That is locally causal dynamical triangulations (Jordan & Loll 2013; S. Jordan's Radboud thesis), which removes the preferred foliation while keeping local light cones.
- **The concrete next step would be a 2+1 locally causal engine.** Its moves would be the standard Pachner moves restricted to keep each vertex's light-cone structure, with no global time label.
- **The question it would test:** does a heavy counted particle then remove cells by the GR amount?
- **Cost:** a new engine, several sessions. The present CDT engine (valid, Stages 1a–1a4) becomes its foliated control.

## Open points

- **Whether summing over the local lapse in counts is the same as integrating N(x) in the continuum.** For the Euclidean path integral, the conformal-factor problem makes the lapse integral ill-defined. Locally causal DT avoids it with a Lorentzian structure, but its Wick rotation is less clean than in CDT.
- **Whether the Stage 1b result changes the priority.** If Stage 1b's B3 fails, so that the counted coupling already gives 8πG_eff, then Option 2 is less urgent.
