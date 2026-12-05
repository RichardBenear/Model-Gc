# EX-GC117 plan — one G and the full gauge identity for the spinor-coupled counted vacuum

2026-12-05 | EXPLORATORY | Claude | Richard: "go ahead with the suggested next steps" (20:13 UTC), after GC116. No cap named, so the default **2 core-h** applies, with an in-run stop at 1.9. GC116 is not yet closed. CVM, our construction.

## Why

GC116 showed that coupling the fermions to the metric as spinors (D_Hodge + V_R) removes the ghost, keeps the uniform-term cancellation, and gives tensor speeds within 3% of 1. G is now set by the lattice spacing. Two things GR needs remain untested with V_R:
- **One G.** The lapse (Newtonian) stiffness and the tensor stiffness must come from one Einstein–Hilbert term: 2K₊/K_N = 1/4. GC112 got 0.249 for the Hodge vacuum. Now the uncancelled lattice-scale part of V_R dominates, so the ratio is a new test.
- **Full gauge identity.** H g = 0 on all ten metric components, not only the diagonal g†Hg measured in GC113 (Codex's point).

## Method

**Part A (one G).** Spectrum C, μ = 0.1, L = 20, q = 0.01.
- K_N = Σ w [Π(lapse, q x̂) − Π(lapse, 0)]/q², with lapse tensor diag(−2, −2, −2, 2) as in GC108. Fermions with V_R (3 new jobs); bosons Hodge (GC113 records).
- K₊ = axial + polarisation from GC116's temporal invariants.
- Ratio 2K₊/K_N.

**Part B (gauge identity).** A new bilinear engine `respB` gives Π_AB for a list of tensors in one pass. It generalises `exgc106.pieces` to symmetric bilinear second-order pieces. Checked before the run: Π_AA equals `exgc116.resp` to ≤ 1e-13, the polarisation identity holds to 1e-14, and imaginary parts are ≤ 7e-17, with and without V_R (`results/EX-GC117/checks.json`).
- **Setup.** Momentum q = 0.02 · (1, 0, 0, 1)/√2, a mixed x–time direction. Gauge modes g_ξ are GC113's cube-averaged symmetric gradients for ξ along each of the four axes.
- **Measurement.** Subtracted H g: v_i = [Π(q; e_i, g_ξ) − Π(0; e_i, g_ξ)] on the ten orthonormal basis tensors e_i. Subtracting q = 0 removes q-independent Hessians: the cosmological term, whose tadpole would otherwise enter the identity, and GC113's non-covariant uniform term.
- **Normalisation.** ρ_ξ = |v| / |Π(q; TT) − Π(0; TT)|, with TT the transverse (y, z) tensors at the same q, averaged over + and ×.
- **One flavour is enough.** Each flavour's operator is separately covariant, so the identity is tested per flavour: one spinor-coupled fermion at m = 0.1, L = 20, with the same flavour Hodge-coupled as a control. Its lattice-scale stiffness, which is what V_R adds, is fully present in a single flavour.

## Scored predictions

| | Prediction | Prior |
|---|---|---|
| S | Bilinear engine checks as above (≤ 1e-12); imaginary parts ≤ 1e-12 in production | high |
| Q1 | **One G**: 2K₊/K_N = 0.25 within 5% for spectrum C with V_R | moderate |
| Q2 | **Gauge identity with V_R**: ρ_ξ ≤ 2% for all four ξ (m = 0.1, spinor coupling) | moderate |
| Q3 | **Control**: the Hodge-coupled flavour satisfies the same bound | moderate to high |

**Reported, not scored:** K_N and K₊ separately; ρ without the q = 0 subtraction; the components of v.

## Frozen reading

- **Q1 and Q2 pass.** The spinor-coupled counted vacuum gives linearised GR at long wavelength: one G, one light cone to 2–3%, and the gauge identity.
- **Q1 fails.** The lattice-scale V_R stiffness is not Einstein–Hilbert-shaped. A second Lorentz-invariant structure is present, or the placement of V_R is not covariant.
- **Q2 fails and Q3 passes.** V_R breaks diffeomorphism invariance at this order. Revisit its placement or its second-order terms.
- **Q3 fails.** The test itself, with the gauge-mode definition and q = 0 subtraction, needs fixing before reading Q2.

## Budget

- **Part A:** 3 jobs at about 40 s each.
- **Part B:** 3 bilinear jobs (spin at q, Hodge at q, q = 0), each about 25–30 core-minutes at L = 20 with 46 pairs (scaled from 176 s at L = 10 with all 136 pairs).
- **Total** about 1.4 core-h. Cap 2, in-run stop at 1.9.
- No grid check this time. GC116 showed that the lattice-scale stiffness changes by 6e-7 from L = 20 to 24.
