# Fermion-derived bosons and spontaneous vacuum ordering

**Date:** 2026-12-23 · **Status:** Research discussion / hypothesis, not an EX-GC run or an established CVM result.  
**Participants:** Richard Benear and ChatGPT/Codex.

## Motivation

Richard prefers a single microscopic geometric structure within each original CVM event that generates both fermionic and bosonic behaviour, rather than independently specified fields or a separate regulator sector.

The two questions that initiated this discussion were:

1. Can a fermionic field produce bosons as a consequence of its topology, either through fermionic phase relationships or through exciton-like collective excitations?
2. Why do most CVM studies require an externally imposed perturbation? Could spontaneous symmetry breaking generate the vacuum structure without that initial impetus?

The second question is particularly important. Much earlier CVM work measured the response of an assumed vacuum to an imposed strain, ripple, matter insertion or excitation. This measures properties of the vacuum, but does not by itself explain how those properties arise. A self-organizing vacuum could provide a more fundamental starting point.

## 1. Three possible ways to obtain bosons from fermions

### A. Topological pairing

The internal ring in [GC171](../results/EX-GC171/EX-GC171_note.md) has a candidate antiperiodic fermionic sector. A spinor transported once around that cycle may acquire a minus sign:

`ψ(θ + 2π) = −ψ(θ)`.

A bilinear of two such fields, with compatible transformation laws, is periodic. The two minus signs cancel. This offers a potential microscopic explanation for the different fermionic and bosonic ring boundary conditions previously supplied as separate inputs.

This establishes a possible transformation property, not a propagating composite particle. A physical, gauge-invariant bilinear, its interaction, dispersion, and coherent propagation would still have to be derived. The spinor sign by itself does not create a Goldstone mode.

### B. Spontaneous fermionic condensation (preferred candidate)

The Nambu–Jona-Lasinio (NJL) mechanism provides a precedent for interacting fermions developing a nonzero vacuum condensate. A scalar collective field and its phase partner can be represented schematically by

`S ~ ψ̄ψ`, `P ~ ψ̄ iγ₅ψ`, `Φ = S + iP`.

If the underlying rules have an appropriate continuous global symmetry and the vacuum spontaneously selects a nonzero condensate, small phase fluctuations can become Goldstone modes. Amplitude fluctuations are generally massive. The same condensate can contribute to a fermion mass. The interaction and the symmetry, however, must come from the physical construction; they are not guaranteed by topology or by the presence of a ring.

The important distinction is that a nonzero condensate could be the preferred ground state, rather than an excitation requiring an external source. No continuously supplied energy is required to maintain a ground-state order parameter. Goldstone waves are possible excitations about that ground state; they are not necessarily populated in it. In a finite symmetric system a unique exact ground state normally preserves the symmetry, so genuine spontaneous symmetry breaking would be a collective property of the connected vacuum in the appropriate large-system limit. A single small element may instead support local correlations or approximate order.

One complex condensate has two real components. Two independent complex condensates would offer four real components, potentially relevant to GC174X, but neither two independent condensates nor four Goldstone modes follows automatically from a single Dirac field. The number of physical modes must follow from the symmetry, dynamics and constraints.

### C. Exciton-like particle–hole pairs

In condensed matter physics, an occupied fermionic state can be excited, leaving a hole. A bound particle–hole pair can behave as a composite boson, and such pairs may condense. A CVM analogue would require an identifiable occupied fermionic spectrum, a particle–hole excitation and a geometric interaction that binds the pair.

In this form the proposal appears to require an excitation, as Richard noted. A spontaneous excitonic condensate is also possible in principle if the unperturbed interacting ground state favors it; in that case it overlaps with route B. Neither the existence of appropriate bands nor binding has been demonstrated in CVM.

## 2. Why spontaneous ordering is attractive for CVM

The proposed line of investigation is:

1. Begin with the existing microscopic geometry, event-centered support and fermionic topology.
2. Ask whether their intrinsic interactions favor an ordered vacuum/fermionic condensate, without externally supplying an excitation or a condensate.
3. Determine whether fermionic mass and bosonic amplitude/phase modes arise from the same ordered state.
4. Derive the coupling of these modes to deformation and curvature.
5. Only then ask whether the resulting vacuum has the cancellation properties and attractive curvature response seen conditionally in GC174X.

This is a hypothesis, not a claim that spontaneous ordering automatically induces Einstein gravity. A perfectly symmetric classical initial condition can remain symmetric even if unstable; one need not infer a literal historical transition from the ground-state analysis. An infinitesimal diagnostic source or a small numerical seed may help identify the phase, but the result must survive removing it.

## 3. Connection to earlier CVM studies

| Earlier work | Relevance and remaining limitation |
|---|---|
| [GC159-P20](../results/EX-GC159/P20/README.md) | A supplied four-fermion interaction in a finite-cutoff counted model produces a nonzero collective field above a threshold and a dynamical mass. The interaction was an added assumption; the example used a discrete chiral symmetry and does not establish Goldstone modes. |
| [GC159-P26](../results/EX-GC159/P26/README.md) | Axial torsion supplied an attractive scalar exchange channel, but was subcritical in the matched local calculation. The true microscopic Wilson interaction was not established. |
| [GC171](../results/EX-GC171/EX-GC171_note.md) | Candidate fermion sign and mass from internal winding; the consistent co-transport reading was post hoc. Shape-cycle energy, dynamics and vacuum-sector selection still need derivation/confirmation. |
| [GC174W](../results/EX-GC174/EX-GC174W_note.md) | Simplex-centered independent volume modes had mismatched support relative to vertex spinors, inadequate literal contact rank and problematic conditional registry selection. Event-centered common microstructure remains an open design. |
| [GC174X](../results/EX-GC174X/EX-GC174X_note.md) | Four real scalar fields co-located with a Dirac field and constructed from its spin-free shared operator cancel uniform strain on the tested regular substrate. Attractive signed ripple response was found without PV fields, but production curvature runs omitted the internal ring, three of five success criteria failed, and the odd-in-mass Wilson term survives. Four independent modes and their common coupling were assumed, not derived. |

We should not repeat P20 merely by introducing a new tunable attractive interaction. The new question is whether the internal topology and allowed geometric dynamics provide that interaction and its bosonic spectrum.

## 4. Relevant physics references

- Nambu–Jona-Lasinio mechanism: see T. Hatsuda and T. Kunihiro's historical discussion, [BCS, Nambu–Jona-Lasinio, and Han–Nambu: A sketch of Nambu's works in 1960–1965](https://academic.oup.com/ptep/article/2016/6/06A101/2330177). The scalar/pseudoscalar condensate example motivates route B. (The paper should be consulted for its precise conventions.)
- H. Watanabe, [Counting Rules of Nambu–Goldstone Modes](https://arxiv.org/abs/1904.00569) (2020): the spectrum of gapless collective modes depends on the actual broken continuous symmetries and dynamics, not just component counting.
- J. P. Eisenstein, [Exciton Condensation in Bilayer Quantum Hall Systems](https://doi.org/10.1146/annurev-conmatphys-031113-133832) (2014): a physical example of composite particle–hole coherence, not a direct model of the CVM vacuum.
- C. T. Hill and D. S. Salopek, [Calculable Nonminimal Coupling of Composite Scalar Bosons to Gravity](https://lss.fnal.gov/archive/1991/pub/Pub-91-031-T.pdf), Annals of Physics 213, 21–30 (1992), [DOI](https://doi.org/10.1016/0003-4916(92)90281-P). Their NJL calculation derives a scalar curvature coupling ξ = 1/6 in the stated approximations. This is relevant because GC89 demonstrated the sensitivity of induced gravity's sign to the microscopic curvature prescription. It does **not** establish that CVM inherits ξ = 1/6 or that the composite scalar automatically yields positive G; these must be calculated for CVM.

## 5. Proposed analytical screening before any run

- **Symmetry audit:** Determine which phase transformations of the actual GC171/174 event-centered fermionic operator are genuine continuous global symmetries, which are gauge/basis choices, and which are explicitly broken by the mass, ring twist or Wilson terms.
- **Interaction audit:** Identify what geometry-derived interaction could drive a condensate. Check its sign and strength rather than introducing a fitted four-fermion coefficient. If the current topology supplies no interaction, record that obstruction.
- **Ground-state and mode audit:** Determine whether an ordered ground state is preferred at zero external source and whether independent gauge-invariant scalar/pseudoscalar or pairing channels have physical propagating modes. Distinguish gapless Goldstone-like modes from massive amplitude modes or unbound particle–hole continua. Do not target four modes by adding copies.
- **Common geometric response:** If the previous screens pass, derive the bosonic effective action, including its strain/curvature terms, from the same microscopic rules. Compare it against GC174X as a conditional benchmark, not as a prescribed answer.
- **No double counting:** The collective composite modes are built out of the underlying fermions. In any effective vacuum-action calculation, count the microscopic variables only once. An auxiliary-field transformation or equivalent controlled treatment must avoid adding independent boson determinants to an unchanged fermion determinant without justification. The flat-space mode match, odd-mass cancellation, attractive sign, one-G and real-time propagation remain separate checks.

These are proposed desk checks, not a frozen plan, a new experimental stage or authorization to tune/move to production.

## Decision from the discussion

Give priority to spontaneous ordering rather than a model that requires an arbitrary initial disturbance or independently supplied regulator fields. Retain topological fermion pairing and exciton-like condensation as possible microscopic realizations of that mechanism. The goal remains to explain the origins of mass, bosonic fields and gravity together through the same discrete geometric vacuum.
