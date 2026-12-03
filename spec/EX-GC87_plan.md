# EX-GC87 plan — does the firing-rate attraction survive the counted fermion?

2026-12-03 | EXPLORATORY | Claude | Planned 2026-12-03 02:00 UTC; **PI go-ahead 2026-12-03 02:07 UTC ("go ahead")** after Revision 1. **Revision 1 at the end** (after the Codex plan review) supersedes the checks, F2 and the decision rule. Codex 86 review, next step 2. Our construction; not LaViolette's Model G and not Chain Theory.

## Why

85–86 showed that the zero-point energy of a counted boson, with local normal ordering (LNO), gives the firing rate N a positive gradient stiffness K and hence a Newtonian static field. A fermion's vacuum (the filled Dirac sea) enters with the opposite overall sign. If its stiffness is negative and larger than the bosons', the attraction fails for the programme's own matter content. This is the test of 85–86 most likely to fail.

## The counted fermion (frozen here, before any calculation)

48's Wilson–Dirac fermion (r = 1, t = 1), 4 components, Hamiltonian h(k) = Σᵢ αᵢ sin kᵢ + β(m + r W(k)), W = Σᵢ(1 − cos kᵢ).

**Counting weights (37B + equivalence principle, as in 85).** In local proper units a region of firing rate N has lattice spacing 1/N and clock rate N. Flat physics there gives, for uniform N, the coordinate-time dispersion

  ω(k; N) = N · √(N² sin²k + (m + N r W(k))²),

because every lattice-derivative term (the hop and the Wilson term) scales as 1/spacing and the mass does not. For non-uniform N the frozen site rule is:
- every link term (hop αᵢ sin, and the Wilson link part −(r/2)β per link) carries N_x N_y, the 37B two-site coincidence;
- the Wilson on-site part (r β per direction) carries N_x², the same two-firing weight as its links, so that a uniform N reproduces the formula above;
- the mass term m β carries N_x (one-site clock).

This differs from 48, which used the 44 rule (every term × N). That rule is not the counting rule and is not used here.

**Vacuum.** E_sea[N] = sum of the negative eigenvalues of the real-space Hamiltonian (filled Dirac sea). **LNO (frozen from 86):** E_ren[N] = E_sea[N] − Σ_x ε_f(N_x), with ε_f(N) the per-site sea energy of the uniform lattice at rate N, computed from the formula above (ε_f(N) = −(2/V) Σ_k ω(k; N)).

**Background and readouts (as 85–86).** N_x = 1 + ε cos(k x) along a lattice axis; the problem separates in transverse momentum into L² Hermitian 4L × 4L blocks. Π_f(k) from symmetric differences at ε = 0.01, 0.02 with Richardson; Π_f,ren = Π_f − ε_f″(1); fit Π_f,ren = a + K_f k̂² + c k̂⁴ through j = 1–3. Masses m = 0.2 and 0.5 (48's), and m = 0 as a reading; L = 16, 24, 32.

## Predictions and readings (written before any run)

| | Quantity | Prediction | Role |
|---|---|---|---|
| F1 | uniform-N spectrum of the real-space Hamiltonian vs the formula | 1e-12 | code check of the frozen weights |
| F2 | lapse charge of one fermion quantum, q/ω vs ∂ω/∂N from the formula | 1e-8; q/E → 1 at rest, → 2 for a massless mode | the counted fermion is dust at rest and sources T⁰⁰ + Tⁱⁱ (long wavelength) |
| F3 | LNO remnant a/\|ε_f″(1)\|, L = 32, m = 0.2 and 0.5 | ≤ 1e-4 | LNO is local for the fermion too |
| F4 | K_f change L = 24 → 32 | < 2% (m = 0.2, 0.5) | a local stiffness |
| **F5** | **sign of K_f** | **reported, not predicted** | **the physical question** |
| F6 | per-component ratio κ = K_f / (4 K_s), K_s = 85–86's scalar value at the same L | reported | how a fermion component compares with a real scalar |

**Readings, stated in advance:**
- *K_f > 0:* the attraction survives fermions; every counted species stiffens N, and G = 1/(4π Σ K) falls as species are added (Sakharov).
- *K_f < 0, small:* fermions weaken but do not reverse the attraction; the number of real scalars per fermion needed for K_tot > 0 is n* = −K_f / K_s, reported. For the programme's matter (three pion scalars per Skyrme sector) the sign of 3K_s + K_f is stated.
- *K_f < 0, large (n* > 3):* the counted-vacuum mechanism fails for the programme's own matter content, unless the subtraction rule or the fermion counting changes. That would be recorded as the finding.

**Decision rule.** If F1–F4 hold, the record states the sign and size of K_f and the sign of 3K_s + K_f, with the readings above. If F1 or F2 fails, the weights are wrong and nothing is interpreted. If F3 fails, LNO is not local for fermions and the 86 rule does not carry over.

## Checks

- C1. Flat (N = 1) real-space spectrum vs h(k): 1e-12.
- C2. Separate path: full 3D real-space diagonalisation (no transverse separation) at L = 6 and 8 for one axial and one off-axis mode, against the block method: 1e-6 absolute in Π.
- C3. ε-scaling before Richardson: < 1e-3 relative.
- C4. Hermiticity and charge-conjugation symmetry of the spectrum (eigenvalues come in ± pairs at uniform N): 1e-12.

## Budget

L = 32: 1024 Hermitian 128 × 128 blocks per energy, 5 energies per mode, 5 modes, 3 masses: about a minute. All of it under 0.2 core-h in the cloud. Cap: the 2 core-h default.

## Limits

Free fermion, one loop, static N, one Wilson parameter (r = 1). The site rule for the Wilson on-site part is a choice made to keep uniform N an exact rescaling; another choice would change K_f and is out of scope. LNO is assumed (from 86), not derived. Interacting matter and time dependence are separate.

---

## Revision 1 (2026-12-03, after `review/EX-GC87_plan_codex_review.md`; before any run)

The Hamiltonian, the site weights, both masses and the LNO subtraction are unchanged. Changes:

1. **Exact massless bound (Codex).** At m = 0 the whole Hamiltonian is H[N] = D H₀ D with D = diag(N_x), the sea energy is −½ Tr|H[N]|, and the trace-norm triangle inequality gives Tr|D H₀ D| ≤ Tr(D²|H₀|). So the LNO-subtracted massless sea energy is **non-negative for every static profile**, and K_f(m = 0) ≥ 0 if a long-wave stiffness exists. The opposite sign of the bare fermion vacuum does not by itself predict an opposite gradient cost. m = 0 becomes a validation case: **F0**: excess energy ≥ −1e-10 (absolute) for 10 random profiles (L = 8, full matrix) and Π_f,ren(k) ≥ −1e-9 for every axial mode at L = 16–32. The massive signs stay open.
2. **F2 in matching units.** Compare q/ω with ∂ln ω/∂N at N = 1 = 2 − m(m + rW)/ω²; per-mode relative error ≤ 1e-8, exact zero modes excluded. At rest it is 1 for m > 0; 2 for every non-zero massless mode. A failure of F1 or F2 means checking the implementation, convention and comparator first.
3. **Comparators (C2 revised).** Axial modes: block method vs full 3D real-space diagonalisation at L = 6 and 8. Off-axis mode k = (1, 1, 0) at L = 8: full 3D diagonalisation vs an independent momentum-space second-order calculation (divided differences of |E| over the flat 4 × 4 band eigenvectors, coupling p to p ± k). Both compare the **subtracted** response Π_f,ren with an absolute tolerance of 1e-7, using the analytic uniform curvature ε_f″(1). Also: ± symmetry of the spectrum and the sea normalisation on one modulated profile, 1e-12. Benchmark: one 2048 × 2048 Hermitian solve takes 0.4 s here, so the L = 8 checks are cheap.
4. **Scalar comparator and mixture, frozen.** K_s at matching L = 16, 24, 32: 0.028222438910, 0.028457018701, 0.028556479161 (85, full precision, massless). The mixture is three massless pion-like scalars plus **one** four-component Dirac field (its two filled bands are inside K_f): K_tot = 3K_s + K_f, stated separately for m = 0.2 and m = 0.5 (alternatives, not two fermions).
5. **Sensitivity interval and an unresolved outcome.** For each mass, the interval for K_tot is the min/max over: the three-mode fit (j = 1–3), the lowest-mode slope Π_ren(j = 1)/k̂², and the fit constrained through zero (b k̂² + c k̂⁴, j = 1–3), at L = 24 and 32, widened by the C2 discrepancy. Held-out j = 4 is reported against each fit.
   - **Positive** if the whole interval is > 0; **negative** if it is < 0; **unresolved** if it spans 0.
   - F4 (box stability) is read on the interval endpoints; if K_f is too close to zero for a relative change to mean anything, F4 is reported in absolute terms and not scored.
   - A failed F3 is first examined for finite volume and fit bias (the three fits and L = 16/24/32) before it is read as LNO failing.
6. **Stability across the lattice.** Report the combined response 3Π_s,ren(j) + Π_f,ren(j) for every axial j = 1..L/2 at L = 32, and flag any negative mode, since a negative short-wave mode can coexist with positive long-wave K.
7. **Scope of the claim.** Positive K_tot supports long-wave attraction for these free fields, masses, regulator and site weights. Negative K_tot means the uniform reference is unstable to long-wave static variations under this prescription (not a stable repulsive Newtonian force). Unresolved means the run cannot decide.

**Decision rule (replaces the original).** If F0–F2 hold and the checks pass: report the classification of K_tot (positive, negative or unresolved) for each mass, the K_f values, and any negative short-wave mode. The force-between-excitations follow-up stays separate.
