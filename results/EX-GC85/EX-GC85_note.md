# EX-GC85 — does the vacuum of the counted matter give the firing rate its own field equation? (results)

2026-12-03 | EXPLORATORY | PI CLOSED 2026-12-03 (Richard: "close 85, 86") | Claude | Plan `spec/EX-GC85_plan.md` (PI go-ahead 2026-12-03 01:25 UTC; version chosen 01:31 UTC; frozen before the run). Cloud container (Linux, Python 3.13, numpy 2.x). 11 CPU-seconds against a 2 core-h cap. Our construction; not LaViolette's Model G and not Chain Theory.

## Conclusion first

- **Yes, with the attractive sign, but only after the vacuum-energy terms are tuned away.** The zero-point energy of a lattice scalar with the counting weights depends on N in three ways:
  - a **tadpole** A = 2e per site (e = the flat zero-point energy per site, 1.194 for the massless field): the vacuum itself carries a lapse charge, like a radiation gas;
  - a **mass term** Π(0) = 2e for N;
  - a **gradient stiffness** K = 0.0286 (massless) and 0.0266 (m = 0.5) per unit k̂², **positive**, and stable with box size (0.35% and 0.09% change from L = 24 to 32).
- **K > 0 is the attractive sign.** With matter's energy +q δN, minimising the total gives K∇²δN = q, so 1 − N = Q/(4πK r): a Newtonian 1/r field with G_ind = 1/(4πK) ≈ 2.8 per scalar species in lattice units (h = 1) [Correction after the Codex review: the plan wrote 1/(8πK); 1/(4πK) follows from the registered normalisation (½K(∇δN)² plus +q δN) and is the right one. It is a conditional lattice-unit coefficient: it assumes the uniform terms are removed, and no interbody force was measured and h was not varied]. This is Sakharov's induced gravity in the firing-rate sector: G set by the cutoff (G ~ h²), and smaller with more species (G = 1/(4π Σ K)).
- **But the mass term dominates.** Π(0)/K ≈ 84, so without a counterterm ~~N is screened within 0.11 lattice spacings~~ [Correction after the Codex review: √(K/Π(0)) = 0.11 is a ratio of long-wavelength coefficients; reading it as a decay length far below one spacing extrapolates the expansion. The firm statement is that the unsubtracted static response is finite at zero momentum, with no Newtonian pole]: no 1/r at all. The tadpole and the mass term both come from the uniform scaling E_vac ∝ N² (for the massless field exactly: A = Π(0) = 2e to 1e-8). Removing them needs a local substrate term V(N) ~~with V′(1) = A and V″(1) = Π(0): two tunings of the vacuum energy~~ [Correction after the Codex review: an added V needs V′(1) = −A and V″(1) = −Π(0). For the massless field one coefficient does both, because the whole uniform dependence is e N²: Codex proves E_vac[N] ≥ e Σ_x N_x² for any static profile, with equality for uniform N, so subtracting e Σ N² leaves a non-negative energy. The massive field has a different uniform dependence. Nothing yet says why the substrate would make that subtraction], i.e. the cosmological-constant problem in this sector. GR's own vacuum term (∝ N⁻² per cell) has a different shape (V″/V′ = −3, against +1 here), because the lattice cutoff is not Lorentz invariant and the lattice vacuum behaves like a radiation gas (p = ρ/3), not like Λ (p = −ρ).
- **Meaning for the mechanism.** Counting fixes how matter feels N and what sources it (the paper step in the plan). This run adds: the same counted matter's vacuum makes N resist gradients with the attractive sign and a Sakharov-size G. What is still put in by hand is the cancellation of the vacuum's own lapse charge and mass term. So the open piece has narrowed from "N's whole field equation" to "why the substrate's vacuum energy does not depend on N" (one local function V(N)).

## Scores (registered, not re-scored)

| | Quantity | Prediction | Result | |
|---|---|---|---|---|
| P1 | A / 2e, massless | 1 to 1e-9 | 1 − 5.5e-11, 1 + 3.2e-12, 1 − 1.7e-11 (L = 16, 24, 32) | pass |
| P2 | Π(0) / 2e, massless; Π(k) → 2e | 1 to 1e-6 | 1 + 8.0e-9, 1 − 4.4e-9, 1 + 3.4e-9; quadratic fit at k → 0 gives 2.38761 vs 2e = 2.38760 (L = 32) | pass |
| P3 | sign of K | reported | **K > 0**: 0.02822, 0.02846, 0.02856 (massless, L = 16, 24, 32); 0.02648, 0.02658, 0.02660 (m = 0.5) | attractive |
| P4 | K change L = 24 → 32 | < 2% | 0.35% (massless), 0.09% (m = 0.5) | pass |
| P5 | screening length ℓ = √(K/Π(0)), massless | ≤ 2 spacings | 0.109 | pass |

For m = 0.5: A/2e = 0.9776, Π(0)/2e = 0.9761 (the mass term's N⁻² weight changes the uniform scaling slightly), ℓ = 0.106.

By the decision rule: **the counted scalar vacuum gives N an attractive gradient stiffness of Sakharov size; the tadpole and mass terms remain open.**

## Checks

- C1 flat 1D spectrum: 1.8e-15 [Correction: the plan describes a check of the 3D flat frequencies; the code checks the 1D Laplacian eigenvalues].
- C2 separate path, full 3D diagonalisation (no transverse separation): m = 0.5 agrees to 4e-12 (L = 8) and 6e-12 (L = 12). Massless: 8.8e-7 (L = 12, pass) and **1.06e-6 at L = 8, just over the 1e-6 bound**. The massless field has an exact zero mode, and its round-off (√ of ~1e-15 after clipping) enters the second difference at about this level; the block method treats it the same way, so the two paths differ by round-off only.
- C3 ε-scaling (before Richardson): ≤ 2.1e-6 relative (bound 1e-3).
- C4 second-order perturbation theory (Daleckii–Krein divided differences in the flat plane-wave basis), m = 0.5, L = 16, k = 2π/16: 4.7e-11 relative to the diagonalisation.
- Higher order: the quadratic fit in k̂² through j = 1–3 predicts Π at j = 4 to 1.8e-5 (L = 32).

## Deviation

The first execution normalised Π with Σδ²/2 instead of Σδ², in both the diagonalisation and the perturbation path, so every Π and K came out 2× too large. P2 (Π(0) = 2e) exposed it: the code gave 4e. I fixed the normalisation to the plan's stated definition (E₂ = ½ Π Σ δ²) and reran before scoring anything. The sign of K and all ratios (ℓ, P4) are unaffected by that factor.

## Codex review (2026-12-03)

`review/EX-GC85_codex_review.md` accepts the positive static stiffness. It derived a separate exact massless formula, Π(k) − 2e = (1/V) Σ_p [w(p+k) − w(p)]²/[w(p+k) + w(p)] (each term non-negative, which explains the sign), reproduced the saved Π to 1.5e-7, and extended K to L = 48 and 64 (0.028635, 0.028665) and to face-diagonal modes. Corrections applied above (G coefficient, the 0.11 length, the counterterm sign and the one-coefficient massless subtraction, C1). Its next steps: (1) state a physical vacuum-subtraction rule in advance and test it with uniform shifts; (2) show the spatial response with the whole kernel for a localised source, against the lattice Green function; (3) then dynamics and the counted fermion.

## Limits

- Static N only: N's wave speed, which 37C needs to be 1 for no drag, is not tested, and 37A-S2 found the lapse non-dynamical on Y1. A time-dependent N is the next question.
- One loop, free fields; one boson type (the Skyrme pion sector at quadratic order is three copies of this field). Fermions (−½Σω) would contribute with the opposite sign, so the net G depends on the matter content.
- Lattice units: G_ind ~ h² is set by the cutoff, as in Sakharov.
- The counterterm V(N) is not derived. It is the vacuum-energy problem in the lapse sector.

## Files

`src/exgc85.py` (block method, full-3D check C2, perturbation check C4); `results/EX-GC85/EX-GC85_results.json`, `run.log`.
