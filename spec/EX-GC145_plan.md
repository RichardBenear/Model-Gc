# EX-GC145 plan: does the Λ-noise amplitude keep falling as the vacuum's fields get lighter than the cells? (EXPLORATORY, cloud, 3D)

CVM, our construction. PI 2026-12-13 02:38 UTC, card "Plan a cheap 3D check first". Background:
`results/EX-GC145/EX-GC145_desk_note.md` (why α ≈ 2 in EX-GC144).
**Not run.** Needs a go-ahead and a cap: requested **2.5 core-h in the cloud** (in-run stop 2.2; estimate ~1.95 with
the recompute). Driver `src/exgc145_run.py`, scorer `src/exgc145_score.py`, separate recompute
`src/exgc145_recompute.py` are frozen with this commit. Claude: all roles.

## Question
EX-GC144 found α_CVM = 8πG σ_Γ ≈ 2 when the vacuum's fields sit at the cell scale (s = 1, s = regulator mass × cell
size), ~100× what everpresent-Λ cosmology uses. The desk note splits α into (noise ÷ bare vacuum energy) × (bare Λ in
cell units). Both factors depend on s. If the fields are much lighter than the cells (s ≪ 1), the continuum says
ρ ∝ s^d and 1/G ∝ s^(d−2), so α_d ∝ s^(d/2) × (σ/ρ). Whether α really falls at small s depends on whether the
noise-to-vacuum-energy ratio σ/ρ stays put, grows, or falls as the fields get smoother. 4D at small s needs boxes
too large for the cloud (box ≥ 4/s cells across), so this study measures the trend in 3D, where L 16 reaches s = 0.25.

## Desk facts (checked before the plan)
- Continuum bare vacuum density per event in 3D for this spectrum: ρ_c = 0.0122160 s³; induced coupling
  1/(16πG₃) = 7.6735e-4 s (heat kernel, a₁ = −2/3 for one 3D Dirac–Kähler field). Closed forms agree with numerical
  proper-time integrals to 1e-6. EX-GC144 measured ρ = 0.00168/0.01388/0.08835 at s 0.5/1/2 (L16), i.e. +10%, +14%,
  −10% of continuum.
- In 3D the reduced Planck length is ℓ = 8πG₃ = 651.6/s cells. The 3D analogue of the amplitude is
  α₃ = σ_Γ (ℓ/a)^{3/2} (same derivation as the 4D α; 4D gives σ_Γ (ℓ/a)²). Its absolute size has no cosmological
  meaning; its **exponent** in s is the point: continuum scaling with constant σ/ρ gives α₃ ∝ s^1.5 (and α₄ ∝ s²).
- EX-GC144 3D L16 (40 samples): σ/ρ = 0.056, 0.068, 0.080 at s 0.5, 1, 2, a slow rise (~s^0.25). So α₃ ∝ ~s^1.75
  over that range.

## Design
- Same 40 fixed-count samples as EX-GC144's A3L16 (same seeds, so identical complexes; s 0.5, 1, 2 already recorded).
  New mass scales on them: s = 0.25, 0.354, 0.707, 1.414 (point C3L16). Combined: 7 scales from 0.25 to 2, paired.
- Box check at the lightest scale: s = 0.25 at L 12 (40 samples, same seeds as EX-GC144 A3L12) and L 20 (12 new
  samples, seeds SeedSequence(20261213, (144, 3, 20, k))).
- Same engine (`src/exgc133e.py`), same PV spectrum (1.0, 1.3, 1.6, 1.9) × s, Γ = W/2.

## Frozen forecasts (`src/exgc145_score.py`)
- **H1 (noise tracks the bare vacuum energy):** (σ/ρ at s 0.25) ÷ (σ/ρ at s 1) lies in **[0.3, 1.3]** (forecast ~0.7).
  Below 0.3 would mean the noise is smoothed away faster than the vacuum energy falls (α falls faster than forecast).
- **H2 (bare vacuum energy is continuum-like):** the exponent of ρ over s 0.25–1 lies in **[2.6, 3.4]** (continuum 3).
- **H3 (amplitude falls):** the exponent of α₃ over s 0.25–1 lies in **[1.2, 2.3]** (forecast ~1.75).
- **H4 (not box-limited):** σ_Γ(s 0.25, L20) ÷ σ_Γ(s 0.25, L16) lies in **[0.75, 1.33]**.
- Readings: ρ ÷ ρ_c at every s; σ/ρ slope with bootstrap error; L12 values at s 0.25.

## What each outcome means for 4D
- H1–H3 pass: the noise stays a fixed fraction of a continuum-like vacuum energy, so α falls as a power of s.
  Carried to 4D (α₄ ∝ s^(2+q), q = σ/ρ slope), α ≈ 0.015 needs s ≈ 0.06–0.1, i.e. vacuum fields about 10–15× lighter than the
  cells (not the 50× of the EX-GC144 extrapolation, which used the lattice-regime exponent 1.3). That would make
  the observed α a measurement of the CVM's cell size relative to its field content. The 4D check itself would then
  be a PC study.
- H1 fails high (σ/ρ grows as fields get lighter): the noise does not follow the vacuum energy down; small s does
  not rescue α, and another mechanism is needed.
- H3 fails low (exponent < 1.2): α falls too slowly for small s to be a credible fix.

## Recompute (`src/exgc145_recompute.py`)
Exact rational PV weights; ρ_c and 1/G₃ by numerical proper-time integrals (not the closed forms); σ by jackknife and
median absolute deviation; exponent by weighted fit with jackknife errors; W re-factorised with SuperLU for C3L16 k0
against the stored values (≤ 1e-9). Shared: raw records and the GC133E engine.

## Cost and stop rule
Solo timings (cloud): C3L16 (16 masses) 122 s per sample, C3L20 (4 masses) 140 s, C3L12 ~8 s. Production
≈ 40 × 122 + 12 × 140 + 40 × 8 s ≈ 1.85 core-h (+~10% under parallel load); recompute ≈ 0.05.
Round-robin order; in-run stop when ledger + 4 × 200 s reserve > 2.2.
Command: `MODELG_WORKERS=4 python src/exgc145_run.py run 2.2`, then the scorer and the recompute.
Development: the desk numbers plus two solo timing builds on dev seeds (~0.07 core-h); the scorer and recompute were
smoke-tested on synthetic numbers only.
