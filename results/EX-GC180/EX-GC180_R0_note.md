# EX-GC180 R0: adiabatic inertia of the scale factor in the space-only counted sea (EXPLORATORY, desk)

**PI CLOSED 2026-12-24 16:09 UTC ("close 180"; covers the design notes, T1, T2, R0, R0b, R0c, R0d and the entropy-route note).**

Date 2026-12-24. Go-ahead: "do R0" (Richard, 14:07 UTC). Engine: the GC102 8x8 Dirac–Kähler Bloch Hamiltonian. CVM,
our construction. Code `src/exgc180_r0.py` and `src/exgc180_r0_recompute.py`. Records `EX-GC180_R0.json` and
`EX-GC180_R0_recompute.json`. Cost 0.16 + 0.03 core-h on the cloud, against our own stop of 0.2.

## Conclusion first: the forecast failed, and the failure is good news for the rule search

- **The frozen forecast was wrong.** The design note (section 2 of `spec/EX-GC180_realtime_design.md`) forecast a
  positive inertia at every mass. That held for **each flavour on its own**. But the **PV-weighted vacuum of design A**
  (3 flavours, μ·1..3, plus 3 PV partners, μ·4..6, with weights fixed by STr m⁰ = STr m² = STr m⁴ = 0) gives a
  **negative inertia, of GR's sign and of GR's size**:

  | μ | L = 48 | L = 64 | L = 96 | continuum GR value, −STr m² ln m² / 4π² |
  |---|---|---|---|---|
  | 0.1 | −0.004019 | −0.004006 | −0.004002 (1.115×) | −0.003590 |
  | 0.05 | −0.000969 | −0.000943 | −0.000926 (1.031×) | −0.000898 |
  | 0.025 | — | — | −0.000238 (1.060×) | −0.000224 |

  So a uniform change of spatial scale in this sea costs **negative** kinetic energy, −(3/8πG) ȧ² per unit volume, with
  the **same G** that the tensor stiffness (GC179, T1) gives, to 3–12 %. That is the GR scale-factor term, the
  conformal-factor sign, arising from adiabatic (Born–Oppenheimer) response in **real time**.
- **Why.** Each physical flavour's inertia is a sum of squares, so it is positive. The PV partners enter with negative
  weights, and with the STr conditions the sum keeps only the −STr m² ln m² piece. The PV-weighted inertia is the
  kinetic counterpart of the Sakharov tensor stiffness, with the opposite relative sign. That is exactly GR's
  DeWitt-metric pattern: positive for tensor modes, negative for the scale.
- **Consequence for the design.** Section 2 of the real-time design said Born–Oppenheimer spatial rules give the wrong
  sign, and so ruled out route R4. **That argument is wrong for the CVM vacuum as it is defined (with PV weights).** R4
  (a spatial substrate evolving under the counted sea's adiabatic response, lapse as a multiplier) is **not** excluded by
  sign. The positivity argument holds only for a vacuum made of positive-norm flavours alone.
- **Catch.** The negative sign comes from the PV partners, which are negative-weight regulators, not physical states. A
  rule that realises R4 microscopically needs those weights as real contributions with a minus sign (for example
  bosonic or ghost counting in the substrate). With physical, positive-norm flavours alone, the positivity theorem holds
  and the sign is wrong. This is the same place as the GC174 sign questions (whether the sign rests on regulator-scale
  terms).

## What was computed

- H(a) = (1/a)(D + D†) + mΓ (space-only DK sea, GC102). At a = 1, ∂H/∂a = −(H − mΓ), so the pair matrix elements
  are those of mΓ. Per-site inertia M(m) = (1/L³) Σ_k Σ_{h<0<p} 2|⟨p|mΓ|h⟩|²/(e_p − e_h)³. This is the same
  integrand as GC102's clock stiffness κ_t(0).
- Per flavour, M/m² is positive and grows as m falls (L 96: 0.200, 0.231, 0.249 at m 0.08, 0.04, 0.02). The log slope
  between m 0.08 and 0.04 is 0.90 of the continuum value for 2 Dirac fields per site. m 0.02 is affected by the box
  size (mL = 1.9).
- Continuum: per Dirac field, M = (m²/4π²)(ln(2Λ/m) − 4/3). The PV sum is −STr m² ln m²/(8π²) per Dirac field. GR's term
  L = −(3/8πG) ȧ², with the Sakharov G of the same fields (1/16πG = STr m² ln m²/96π² per Dirac field), gives
  M_GR = −3/(4πG) = −STr m² ln m²/(8π²) per Dirac field: the same expression, so the expected ratio is exactly 1. The DK sea has 2 Dirac
  fields per site, hence the factor 2 in the table's last column.

## Checks

- **Separate recompute.** (1) Lattice: GC102's loop-per-k `kt0` (independent code) against the vectorised `inertia`
  at L 24, m 0.2/0.5: agreement to 2e-14. (2) Continuum: a 4x4 Dirac Hamiltonian, pair matrix elements of −α·p taken
  numerically and integrated radially, PV-weighted: agrees with the closed form to 5e-10 (μ 0.1, 0.05). The shared
  dependency is the GC102 Hamiltonian and the design A weights.
- The lattice/continuum ratio falls toward 1 as μ falls at fixed L, except μ 0.025 at L 96 (μL = 2.4, at the
  box-size limit). The μ 0.1 excess (1.115×) comes from the heaviest partner (0.6, about 1.7 spacings).

## Deviations and limits

- The forecast (positive inertia) is recorded as failed and is not re-scored. It was stated for "the space-only sea",
  without saying whether it meant per flavour or PV-weighted. Per flavour it holds; PV-weighted it fails. The
  PV-weighted reading is the one that matters for the CVM, so the overall verdict is FAIL.
- R0 was planned at m 0.1/0.2/0.5. It ran on design A ladders (μ 0.1/0.05/0.025) because the CVM quantity is the
  PV-weighted one. Per-flavour values were added at m 0.02/0.04/0.08. The planned masses differ; that is a deviation.
- Homogeneous mode only, adiabatic (slow) limit, space-only sea, a = 1. No shift or lapse dynamics. The lapse
  constraint is not tested.
- Observation, not tested: GC102's clock stiffness has the same integrand, so its PV-weighted value is the same negative
  number. GC102's "normal sign, opposite to GR" was a per-flavour statement. Its PV-weighted reading is open.

## What to do with it

R4 is reinstated as a candidate. The cheap next step is a desk check of the full homogeneous minisuperspace from the
adiabatic response (scale and lapse together, the PV-weighted GC102 clock term, and whether the lapse enters as a
multiplier), before any CDT run (R1). The rule question then becomes: what microscopic counting gives the PV partners'
minus sign.

## Addendum 1 (2026-12-24, after Codex review `review/EX-GC180_codex_review.md`)

- **R4 is reinstated only as a formal regulated effective action.** The negative sign comes from giving whole positive
  response functions negative PV weights. No ordinary positive-norm system (fermion or boson) can supply it. For
  example, a positive-norm oscillator with ω(a) gives M = ω'²/(8ω³) > 0, and a physical ghost is not an answer. So
  "what microscopic counting gives the PV minus sign" should read "which premise of the positivity theorem fails": the
  geometry is not an independent slow coordinate, or lapse and scale are constrained spacetime variables, or the
  interactions depend on spacetime derivatives.
- **Claude's addition (a reading, tested next as the one-flavour check):** for a massless sea, a uniform spatial
  rescaling only rescales the energies, so the adiabatic inertia is exactly zero, and a mass adds only an m² ln Λ term.
  Covariant induced gravity with the same fields has a Λ² part of 1/G, which a cutoff in space alone never produces.
  The positivity obstruction may therefore be tied to a space-only (non-covariant) cutoff.
- Codex's closed-spectrum check, M = mean_k m² b/(a⁴E⁵) and E0 = mean_k(−4E), reproduces the records to 3e-17
  (M) and 3e-14 (E0).
