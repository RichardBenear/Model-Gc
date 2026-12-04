# EX-GC103 — is the counted link stretch a light-speed wave? (results)

2026-12-04 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC103_plan.md) (with pre-production implementation notes). PI go-ahead 14:05 UTC ("go ahead with GC103 and close gc102"), cap 0.5 core-h. Used 0.021 core-h. Cloud, Linux, Python 3.13, numpy 2.x. Our construction; not LaViolette's Model G and not Chain Theory.

## Result in one paragraph

The counted link stretch behaves like a field, but not like gravity's waves. It has normal inertia and normal stiffness (T1 and T2 pass), so it is a genuine candidate wave, unlike N in GC102. But its long-wave speed is c_T = 2.70 at m = 0.2 and 2.75 at m = 0.5, not 1 (T3 fails). Its static stiffness is K_T/K_N = 0.081 and 0.080 of the N stiffness, not GR's 1/4 (T5 fails), so the waves and the Newtonian potential would not share one G. At m = 0.2 the j = 1 mode sits above the pair threshold (T4 fails); at m = 0.5 it sits below, so there the lattice vacuum carries a real, undamped, faster-than-light tensor mode. Both numbers barely depend on the mass or the box: they are a property of the counted Dirac–Kähler lattice itself. Before local normal ordering the vacuum also gives the stretch a large "graviton mass" Π(0) ≈ −2.8, about 190 times the j = 1 stiffness, which a covariant vacuum would not have (√γ = 1 exactly for this mode). This is the frozen "T3 fails" reading, as GC37A found on Y1 (there 0.78–0.85 after its 2026-11-26 correction, slower than light; here 2.7, faster; the plan quoted GC37A's superseded first-run 0.70–0.78): the counted DK vacuum does not by itself give light-speed tensor waves, and some Lorentz-symmetric ingredient would be needed. The failure of T3–T5 was disclosed from the development run before production; bounds and readings were not changed.

## Scores

| | Prediction | Measured | Verdict |
|---|---|---|---|
| T1 | uniform isotropic stretch scales the m = 0 spectrum by 1/a to ≤ 1e-12; ω-fit κ_t within 1e-4 | 7.1e-15; 6.2e-9 | **pass** |
| T2 | κ_t > 0 and Π_ren > 0 for every (m, L, j ≥ 1) | min κ_t 0.026, min Π_ren 0.015 | **pass** |
| T3 | c_T = 1.00 ± 0.05 at m = 0.2, 0.5 (L = 32); L = 24 → 32 change < 2% | c_T = 2.697, 2.751; change 9e-5, 4e-5 | **fail** |
| T4 | ω_T(j = 1, L = 32) below 2m | m = 0.2: 0.531 > 0.4; m = 0.5: 0.541 < 1.0 | **fail** (m = 0.2) |
| T5 | K_T/K_N = 0.25 ± 0.025 (L = 32) | 0.0809, 0.0795 | **fail** |

**Separate recompute.** The uniform stretch (j = 0) rebuilt from scratch with the 8 × 8 Dirac–Kähler Bloch Hamiltonian over the full 3D momentum grid (y hops weighted e^{−ε/2}, z hops e^{+ε/2}). κ_t(0) and the lattice graviton mass Π(0) agree with the block route to ≤ 2.4e-14 at every (m, L); c_T from them (with the scorer's K_T, a shared dependency) is 2.697 and 2.751. `results/EX-GC103/EX-GC103_recompute.json`.

## Numbers (L = 32)

| m | K_T | κ_t(0) | c_T | K_N (GC102) | K_T/K_N | Π(0) | ω_T at j = 1, 2, 4, 8 | smallest coupled pair gap at j = 1, 2, 4, 8 |
|---|---|---|---|---|---|---|---|---|
| 0.2 | 0.3931 | 0.05405 | 2.697 | 4.8585 | 0.0809 | −2.840 | 0.53, 1.07, 2.20, 4.73 | 0.62, 0.68, 0.96, 1.63 |
| 0.5 | 0.3859 | 0.05100 | 2.751 | 4.8514 | 0.0795 | −2.803 | 0.54, 1.09, 2.23, 4.78 | 1.11, 1.14, 1.33, 1.87 |

Π_ren/k̂² is flat to 1% from j = 1 to 8, so the static stretch stiffness is a clean gradient term. κ_t falls with k (0.054 → 0.035 from j = 0 to 8), so the formal dispersion bends upward. Note the pair threshold column: the smallest gap that the j-mode actually couples to (momentum transfer k), which at m = 0.2 is above 2m = 0.4 but still below ω_T at every j; at m = 0.5 the j = 1, 2 modes lie below their coupled gap.

## What it means

- **Mass does not matter here; the lattice does.** Unlike N (GC102, κ_t(0) ∝ m²), a uniform stretch is not proportional to the Hamiltonian, so the massless sea already makes pairs and κ_t(0) ≈ 0.05 at both masses. Both stiffnesses are set by the lattice cutoff, and their ratio c_T² ≈ 7.3 is a lattice number, not a light-cone number. In a continuum Sakharov calculation both are quadratically divergent and only a Lorentz-invariant regulator forces their ratio to 1; the counted DK lattice is not such a regulator for this mode.
- **Two signs that the counted vacuum is not covariant in the tensor sector:** c_T ≠ 1 and a large Π(0) for a volume-preserving stretch. The N sector (GC85–GC95) did not show this because local normal ordering absorbs N's uniform mode and N's speed never mattered (no N-wave below threshold).
- **Gravitational waves are therefore not yet in the mechanism.** The static Newtonian part (N, GC85–GC96) is induced well by the counted vacuum. The radiative part is not: as built, the stretch is a superluminal field with its own, smaller coupling.

## Possible next steps (not planned)

- A covariance condition on the vacuum: find which lattice-level ingredient makes K_T = κ_t (for example, also stretching the time step or the hop's time weight per direction, or adding the shift/frame-dragging links from GC53–GC55, which in GR mix with this mode only at higher order). This is the lattice version of the "Lorentz-symmetric regulator" that GC37A needed.
- A direct GR-style alternative: take the tensor sector from Y1's linearised Einstein–Hilbert lattice (GC34) instead of inducing it, and test only the matter coupling by GC101's rule.

## Codex review corrections (2026-12-04, [review](../../review/EX-GC95-103_codex_review.md))

Codex independently recomputed all 24 records from the Bloch Hamiltonian and a finite-momentum shear vertex (Π to 1.7e-13, κ_t to 2e-17), which also covers the static slope K_T that this repository's recompute shared with the scorer. Scores stand. Corrections to the reading:
- **T4 and the "above threshold" sentence.** T4 fails as registered (its comparator is 2m), but at nonzero k pairs need the right momentum and a nonzero matrix element. With the full frequency response (not the ω² truncation), the j = 1 root is 0.525 at m = 0.2, below the first coupled gap 0.622, with large residue (Z ≈ 17.7); at m = 0.5 it is 0.537 against 1.109 (Z ≈ 19.1). So **both masses have a real subthreshold, faster-than-light tensor pole at j = 1**, not only m = 0.5 as the paragraph above says. At m = 0.2, j = 2 the root sits on the first coupled pair level with negligible residue (~1e-4 of j = 1).
- **GC37A numbers.** The corrected GC37A values are 0.78–0.85 c with a 2.1× polarisation split (cross stiffer); the plan's 0.70–0.78 and 2.7× are superseded first-run values.
- **Π(0).** It is the static curvature of a prescribed uniform shear; whether it is a physical graviton mass needs the full constraint system (lapse and shift), not this one-mode response.
- **Scope.** One polarisation, one direction. The long-wave slope is not the causal front speed.

## Files

- `src/exgc103_stageA.py` → `EX-GC103_stageA.json` (EH: ½ε̇² − ½(∇ε)², ratio 1/4).
- `src/exgc103.py` (run: records, `sanity.json`, `run.log`), `src/exgc103_score.py` → `EX-GC103_results.json`, `src/exgc103_recompute.py` → `EX-GC103_recompute.json`.
