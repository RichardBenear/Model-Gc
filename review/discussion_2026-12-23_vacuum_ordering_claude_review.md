# Claude review: "Fermion-derived bosons and spontaneous vacuum ordering" (discussion, 2026-12-23)

2026-12-23 · Claude · review of [`discussions/2026-12-23_fermion_derived_bosons_and_spontaneous_vacuum_ordering.md`](../discussions/2026-12-23_fermion_derived_bosons_and_spontaneous_vacuum_ordering.md)
(Richard and ChatGPT/Codex). Our construction. Desk review only; the follow-up check of point 1 is
[EX-GC175](../results/EX-GC175/EX-GC175_note.md).

## Verdict

**The physics in the discussion is accurate and carefully hedged, and its links to earlier studies are fair. Two
points carry more weight than the note gives them.** First, bosons built out of the same fermions probably cannot do
the job GC174X's independent bosons did (cancel the uniform-strain vacuum term). Second, spontaneous ordering explains
*why* the vacuum has structure and mass; it does not remove the need to probe that vacuum with a source. The deciding
quantity for the whole route is the gap equation: does the coupling that the geometry itself supplies exceed the
critical value? P26 found the one candidate (axial torsion) subcritical.

## What is right

- The NJL picture (scalar ψ̄ψ and pseudoscalar ψ̄iγ5ψ condensate, massless phase mode, massive amplitude mode, a
  dynamical fermion mass from the same condensate) is stated correctly, as is the warning that a unique ground state
  of a finite system keeps the symmetry, so true symmetry breaking is a large-volume property.
- Goldstone counting from the broken symmetry and the dynamics, not from component counting (Watanabe 2020), is the
  right reference, and the note correctly says four modes do not follow from one Dirac field.
- Route A (a bilinear of two antiperiodic fields is periodic) is correct as a transformation law, and the note says
  it gives no propagating particle by itself.
- Hill and Salopek (1992) do find ξ = 1/6 for the NJL composite scalar in their approximations, and the note does not
  over-claim it for the CVM. This matters because GC89 showed the induced-G sign is set by the curvature coupling.
- The five linked studies exist and are summarised fairly (checked: GC159-P20, GC159-P26, GC171, GC174W, GC174X).
- The warning not to repeat P20 with a new tunable four-fermion coefficient is the right guard.

## Where I disagree or would add weight

1. **Composite bosons and the GC174X cancellation.** In GC174X the uniform-strain term cancelled because four
   *independent* real scalars, built on the fermion's own spin-free operator, enter the vacuum energy with the
   opposite sign to the fermion loop (flat D†D = P_B ⊗ 1, exactly). A composite boson is not a new degree of freedom.
   After the auxiliary-field rewrite the leading vacuum energy is still the fermion loop at the condensed mass; the
   collective modes enter only through their fluctuation determinant, which is suppressed by 1/N_f at large flavour
   number and, at any N_f, has a kernel (1/g plus the fermion bubble) rather than the fermion's own squared operator.
   There is no reason for it to cancel the fermion's cutoff-scale shape term. The note's "no double counting" item
   is correct, but its consequence is that route B can explain mass and supply scalar modes while probably **not**
   bringing back the cancellation. Checked in EX-GC175.
2. **Spontaneous ordering does not remove imposed probes.** Any theory, GR included, shows its stiffness only through a
   response to a source. Ordering could explain where the vacuum's structure and mass come from (roadmap open
   question 1). The strain, ripple and source tests remain the way to read off its gravitational response.
3. **Lattice obstacles.** Wilson terms break continuous chiral symmetry explicitly, so a Goldstone mode with Wilson
   fermions is only approximate and needs tuning toward a critical line (Aoki); naive and staggered fermions keep an
   exact U(1) but carry doublers or tastes. The construction-B spinor uses Wilson terms. Separately, no continuous
   symmetry breaks in two Euclidean dimensions (Mermin-Wagner-Coleman), so 1+1D screens, and 2+1D screens with a short
   compact time direction (effectively finite temperature), cannot show genuine ordering; 2+1D at zero temperature
   and 3+1D can.
4. **The gap equation is the real gate.** Spontaneous mass needs an attraction above the critical coupling (P20's
   threshold, 0.717 in its units). The note's interaction audit should be the first desk step, with the sign *and*
   strength of the geometry-supplied channel compared to that threshold. P26's axial torsion channel was subcritical;
   if every geometric channel is, the route closes without tuning.
5. **Smaller points.** A massless Goldstone mode is a long-range scalar; it couples derivatively, which weakens but does
   not remove fifth-force and equivalence-principle questions (compare the zero-mode concern in the GC174 review).
   The axial U(1) can be anomalous in curved space (the gravitational contribution to the axial anomaly); if the
   phase mode is the axial one, that should be checked before it is counted as a Goldstone mode.

## Filing

Keep the discussion in `discussions/`. Studies from it take ordinary numbers under `results/` (EX-GC175 onward). The
catalog tag "vacuum ordering / condensate" was added to `catalog/vocabulary.csv` so the prior-work check finds this
line (it also tags GC159-P20 and P26).
