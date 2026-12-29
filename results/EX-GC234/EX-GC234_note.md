# EX-GC234 (EXPLORATORY): one unpaired Kähler–Dirac fermion on equal-sided 2+1D triangulations: no knob in the rule, but its "G" moves with the measure normalisation

Our construction (CVM). 2026-12-29 | Claude | Go-ahead: Richard picked "Reuse 2+1D engine first" (decision card, 15:06 UTC), after asking to build the Kähler–Dirac fermion on an equal-sided random triangulation. Compute: seconds (re-analysis of committed EX-GC122 Stage 2 records; no new configurations).
Closure: PI CLOSED on merge of the record PR, unless the PI says "it's open".

**Deviation:** the re-analysis took seconds and was run before the LOG row was written. No forecast was frozen, so every reading below is post hoc.

## Prior-work check
- Question: on equal-sided random triangulations with no Wilson r and no Pauli–Villars partners, does the substrate fix the fermion's share of 1/G?
- Searches: `--search triangulation`, `"dynamical triangulation"`, `equilateral`, `Dirac-Kahler`; grep for Kähler–Dirac in spec/results.
- Closest earlier studies:
  - EX-GC122 Stage 2: Kähler–Dirac on 2+1 CDT, no gravity action, PV-weighted. It stiffens the geometry (c_K −0.025 per flavour), but the sourcing test failed.
  - EX-GC227 Stage A: Kähler–Dirac on a Delaunay network, stopped by the sliver obstruction.
  - EX-GC202/203: the per-field cell-volume weight V^p is free.
- New: the unpaired fermion's coefficients. **Existing data answer it** (GC122 stored F(m) per mass per configuration). Class: extension. Recommendation: re-analyse, no run.

## Result
1. **The rule has no knob, and the fermion does shift Newton's coupling.** On an equal-sided 3D triangulation the Einstein (Regge) action is a count: N1 = N0 + N3 and N2 = 2N3, so it is a combination of N0 and N3. The N0 coefficient of the fermion's free energy is therefore its induced shift of k0 (the bare 1/G): **+3.39(3), +3.34(2), +3.27(2)** per flavour at m = 0.2, 0.5, 1. That is the Einstein sign, of order one per vertex, and nearly independent of the mass.
2. **But that number is mode counting, and it moves with the measure.** Each added vertex adds one edge mode to L1. Rescaling the operator (or the field measure) by s, i.e. choosing a different cell unit inside the logarithm, shifts the coefficient by exactly ln s (checked: 0.693147 for s = 2). So the N0 coefficient is set by a normalisation convention per field, not by the substrate. This is the same free per-field weight met as the cell-volume power p in EX-GC202–208, in another form. The Pauli–Villars supertrace in GC122 removed it only because its weights sum to zero, which brings back the partner masses as knobs.
3. **The normalisation-free shape coefficient is not a stable coupling.** The coefficient of the volume-profile kinetic term K is unchanged by the rescaling, but it differs between ensembles: −0.152(39) at k0 = 0 (arm E_M0), +0.022(13) at k0 = 4 (arm R_M0). That difference is z ≈ 4, and the two worldline arms are unresolved. Even the N0 coefficient differs between the two ensembles: 3.39 vs 3.07. A configuration-level regression on an equal-sided ensemble does not isolate a local Einstein coefficient.
4. **The planned scalar run was not done.** Its share would carry the same ½ ln s ambiguity per vertex, so the fermion-to-scalar ratio is not fixed either. Compute saved: about 2 core-h.

## Reading
Removing r (equal-sided cells, Kähler–Dirac) removes the regulator knob, but it does not remove the freedom. On a triangulation where every cell is the same, the Einstein term is literally "number of vertices". Any field's contribution to it is dominated by how many modes a vertex adds and in what units they are counted. That is a measure choice per field. So "one substrate fixes each field's share of G" needs a rule that fixes the field measure (the normalisation of each field's modes in cell units). Neither the Wilson line (GC227–233) nor the equal-sided line supplies one.

Files: `src/exgc234.py` → `results/EX-GC234/reanalysis.json`. Platform: Linux cloud.
