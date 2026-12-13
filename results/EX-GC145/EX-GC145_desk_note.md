# EX-GC145 desk note: why the CVM's everpresent-Λ amplitude is ~100× too large (EXPLORATORY, development only)

2026-12-13 | Claude | CVM, our construction. PI 01:54 UTC: "go ahead and close and let's find why the scale is wrong".
Uses the closed EX-GC144 records plus a small development check (`src/exgc145_dev.py`, dev seeds 20261214,
`results/EX-GC145/dev/`, ~0.1 core-h cloud). Nothing here is scored.

## Answer
α = 8πG σ_Γ / a² splits exactly into two factors:

α = (σ_Γ / ρ) × (8πG ρ a²),  with ρ = mean vacuum action per event (the bare, cell-scale vacuum energy).

From the EX-GC144 4D L4 records at s = 1: σ_Γ/ρ = 0.128 and 8πG ρ a² = 1094.5 × 0.01529 = 16.7, so α = 2.14.
1. **The noise is a fixed fraction of the bare vacuum energy.** σ_Γ/ρ is 0.10–0.13 in 4D and 0.06–0.09 in 3D,
   at every box size and mass scale tested. The noise is the sample-to-sample wobble of the CVM's own cell-scale vacuum
   energy.
2. **The bare vacuum energy is Planck-sized relative to the induced G.** 8πG ρ a² = Λ_bare a² ≈ 17. Both ρ and 1/G
   come from the same cell-scale fields, so their ratio has no loop-factor suppression; it is ~m² ~ 1/a². This is the
   usual cosmological-constant problem.
3. Number = volume (GC121) removes the mean ρN exactly, but not the ~10% wobble. **So the 100× gap is the
   cosmological-constant problem coming back through the noise.**
4. Causal sets are in the same position: Sorkin's own heuristic gives α of order 1; the 0.01–0.02 of the everpresent-Λ
   fits is a fitted number, not derived.

## What does not fix it (checked)
- Fixing the counts of higher cells: they explain about half the 4D variance; removing that part takes α from 2.14 to
  1.52 (s 1) and 5.33 to 2.68 (s 2).
- Cancelling the one-loop continuum vacuum energy with a fifth regulator (STr m⁴ ln m² = 0; masses 1.0–2.2):
  ρ falls 4–5×, noise falls 3.5× (3D) and 8.7× (4D L3), but G weakens 3× (STr m² ln m² 0.108 → 0.035).
  Net 4D L3 α: 1.70 → 0.61. Development check, 16 samples.

## What would fix it
A hierarchy between the cell and the vacuum's fields. EX-GC144 measured α ∝ s^1.3 (s = regulator mass × cell size;
noise and ρ both ∝ s^3.3 in 4D, 1/G ∝ s²). If that law holds at small s, α = 0.015 needs s ≈ 0.02: cells ~50× finer
than the heaviest vacuum field's wavelength (Planck length ~1,600 cells). Then the observed α would measure the CVM's
cell size relative to its field content instead of being a puzzle. The s^1.3 law is so far tested only at s = 1 and 2
in 4D (and 0.5–2 in 3D, for the noise alone).
