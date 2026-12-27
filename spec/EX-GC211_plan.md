# EX-GC211 — Which symmetry protects circulation at π flux?

2026-12-27 · Codex · EXPLORATORY · Richard requested the investigation and publication as EX-GC211. Forecasts below precede running this study. The free L=18 pair was already known from the [GC210 review](../review/EX-GC209-210_codex_review.md).

Prior search included 392 rows through [PR 265](https://github.com/RichardBenear/Model-Gc/pull/265), ring and twist studies GC164–174, GC143 and GC210, plus a search of historical notes for persistent currents, half flux and opposite currents. GC170 concerns spinor signs and internal twists. GC210 excludes a degenerate Fermi level. No equivalent protection test located.

Model: spinless periodic ring, nearest hopping 1, fixed half filling, external flux Φ. Real density interaction V sum n_j n_(j+1). At π use real antiperiodic hopping. Test complex conjugation in this gauge and translation including its boundary sign. Analytic expectation before computing: for L=4k+2 the odd-particle translation has no real eigenvalue at π. Its conjugate sectors pair. Translation alone or spinless reversal alone need not suffice.

## Frozen checks

- S1. L=6,10,14,18 at π, V=0,1,4. Lowest splitting below 1e-9, next gap above 1e-6. Diagonalize the current within the two-state space. Opposite currents above 1e-6 in magnitude, free magnitude 2/L within 1e-9. Check translation and real symmetry algebra.
- S2. At L=18, V=0 and 1, add +0.05 to site zero. Predict splitting above 1e-5 and unique stationary ground state with zero current. For free fermions also test defects 0.001 and 0.01, expecting splitting within 2% of 2u/L.
- S3. L=18, V=0,1. Repeat +0.05 every third site (translation by three preserved), then every second (only translation by two). Expect paired then split with thresholds as above. Free L=16 at half filling should have a unique ground state.
- S4. Free L=18, flux π ± 0.01. Expect unique ground states, opposite currents and gap within 1% of 4(0.01)/L.
- S5. Analytic counterexample designed before the run. Add uniform third-neighbor hopping 1/3 with triple link phase. Dispersion becomes −8 cos³(q)/3. Expect preserved doublet with projected current below 1e-9 at π. Check by independent single-particle diagonalization.

Check eigenpair residuals below 1e-8, verify all free gaps independently using one-body spectra and small interacting rings with a separate dense construction. Keep failures. No geometry or experimental vacuum claim. Only local CPU computations.
