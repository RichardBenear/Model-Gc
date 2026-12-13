# EX-GC144 plan: does the CVM inherit causal set theory's "everpresent Λ"? (EXPLORATORY, cloud)

CVM (Counted-Vacuum Model), our construction. PI 2026-12-12 23:05 UTC: "yes, go ahead" (plan steps 1 and 2 of the
coordinator's three-step outline; step 3, cosmology, is not planned here).
**Not run.** Needs a go-ahead and a cap: requested **3 core-h in the cloud** (in-run stop 2.6 in the ledger; estimate
~2.3 for production plus ~0.25 for the recompute). Driver `src/exgc144_run.py`, scorer `src/exgc144_score.py` and the
separate recompute `src/exgc144_recompute.py` are frozen with this commit. Claude: all roles.

## Background in one paragraph
Causal set theory's best-known prediction (Sorkin; Ahmed, Dodelson, Greene and Sorkin 2004, "Everpresent Λ",
astro-ph/0209274) is that the cosmological constant Λ is not zero but fluctuates, with size about 1/√V, where V is the
4-volume of the past light cone counted in Planck cells. Today V ≈ 10^240 cells, so Λ ≈ 10^-120 in Planck units, close to
the observed 2.9e-122 (Λ ℓ_P², with ℓ_P the Planck length). The reasoning: Λ is the "price" of 4-volume, the volume is a
count of events, and a count of random events is uncertain by √N. GC121 showed that in the CVM, "number = volume" removes
Λ as a tuned constant. This study asks whether the CVM also inherits the fluctuating remainder, and with what size.

## Step 1: desk check (paper only; this section is the result)
1. **Λ is the partner of the event count, exactly.** The CVM's induced action on a sample of N events is
   Γ = −ln Z of the counted vacuum (here: one Pauli–Villars (PV) balanced Hodge Dirac–Kähler (DK) fermion, Γ = W/2 in the
   GC133E engine's notation). Its long-wavelength form is Γ = ∫√g [ρ − R/(16πG) + O(R²)], with ρ = Λ/(8πG). With
   number = volume, each event is one fixed proper 4-volume a⁴, so ∫√g = N a⁴ exactly, and the first term is
   ρ a⁴ N. So in the induced action Λ multiplies the event count and nothing else: ∂Γ/∂N at fixed local geometry is
   ρ a⁴ = Λ a⁴/(8πG). Because N is fixed, ρN is a constant and drops out of the field equations (GC121; this is
   unimodular gravity, with Λ returning only as an integration constant). This is the CVM form of Sorkin's statement that
   Λ and the 4-volume are conjugate.
2. **What a random substrate adds.** On one random sample, the realised Γ is not exactly ⟨ρ⟩a⁴N. It is
   ρa⁴N + δΓ, where δΓ comes from the random arrangement of the events. If the vacuum's contributions are local
   (the PV-balanced field has a correlation length of about 1/m) and independent beyond that length, δΓ is a sum of
   about N independent pieces, so sd(δΓ) = σ_Γ √N, with σ_Γ the noise per event. The Λ that a region of N events
   "reads" then fluctuates by **δΛ = 8πG σ_Γ / (a⁴ √N)**: the everpresent-Λ scaling.
3. **The amplitude is a CVM number.** Ahmed et al. write ρ_Λ = S/N, where S is a random walk with steps α ξ √δN
   (ξ of unit variance), in units with 8πG = 1 and one element per reduced-Planck 4-volume (up to an O(1) factor).
   Identifying S with δΓ gives
   **α_CVM = 8πG σ_Γ / a².**
   Both σ_Γ and G come from the same counted vacuum, so α_CVM is computed, not fitted. Ahmed et al. found that
   α ≈ 0.01–0.02 gives today's dark-energy fraction "reasonably often", while α ≈ 1 makes the total energy density go
   negative and the model breaks. Later tests (Zwane, Afshordi, Sorkin 2018, arXiv 1703.06265; Das, Nasiri, Yazdi 2023,
   arXiv 2304.03819 and 2307.13743) fit supernovae comparably to ΛCDM in some realisations but struggle with the cosmic
   microwave background (CMB).
4. **What the desk check cannot settle (stated plainly).**
   - The 1/√N law is the central limit theorem for local, short-range-correlated contributions. It fails only if the
     substrate's contributions are anticorrelated (a "hyperuniform" cancellation, falling as 1/N or faster, which would
     predict a much smaller Λ) or correlated over long ranges (falling slower). Fixing the count removes only the global
     zero mode. So the exponent test in Step 2 checks locality and additivity; it is not a deep prediction. **The amplitude
     α is where the CVM says something new.**
   - On one fixed substrate δΓ is also a constant, so it would drop out like ρN. It acts as a Λ only if the count grows
     and new events add fresh, independent noise, as in Sorkin's cosmology. The CVM has no growth rule yet, so this
     link is assumed, not derived. A Λ that varies in space and time is also not exactly Λ g_μν (energy conservation);
     the everpresent-Λ models share this issue.
   - α depends on how the regulator masses compare with the cell size, s = m a. The CVM has not fixed s. Step 2
     measures α at s = 1 and 2 in 4D.
   - G is the continuum heat-kernel value for this field content: 1/(16πG) = s² Σ c_i m_i² ln m_i² / (24π²)
     (a₁ = −4R/3 for one DK field = four Dirac fermions), giving 8πG = 1094.5 a² at s = 1 and 273.6 a² at s = 2. GC140
     found the lattice induced coupling equal to the continuum within noise (2+1D). Forms, not the CVM's spinors (as in
     GC133E); Euclidean 4D substrate.

## Step 2: lattice test
### Construction (reuses `src/exgc133e.py`, the GC133E engine, unchanged)
- **Fixed-count ("number = volume") substrate:** exactly N = L^d uniform random points on a periodic box of side L
  (unit density, a = 1), Delaunay complex in the metric. (GC133E used a Poisson count; here N is exact, so the noise is
  from the arrangement only.)
- Field: Hodge DK, all form degrees, W(m) = −Σ_k ln det(Δ_k + m²), masses s × (1.0, 1.3, 1.6, 1.9) with PV weights
  (1, −2.4375, +1.9714, −0.5339) (Σc = Σcm² = Σcm⁴ = 0). Γ = ½ Σ c_i W(s m_i).
- Per point: σ_Γ = sd(Γ)/√N over samples (noise per event), sd(Γ/N) (noise of the realised vacuum density), mean Γ/N
  (the lattice vacuum energy, the part number = volume removes).
- Seeds: SeedSequence(20261213, spawn_key=(144, d, L, k)); development used 20261212 (not reused).

| point | d | L | N | samples | mass scales s |
|---|---|---|---|---|---|
| A3L6–A3L16 | 3 | 6, 8, 10, 12, 16 | 216 to 4096 | 40 each | 0.5, 1, 2 |
| B4L3, B4L4 | 4 | 3, 4 | 81, 256 | 48 each | 1, 2 |

3D gives the long lever arm in N (×19) cheaply; 4D is the target dimension. 4D box 5 is not affordable (development: one
sample did not finish in ~1,100 s per core with three mass scales).

### Development (before this plan; cloud; dev seeds; `results/EX-GC144/dev/`, `dev_summary.json` from the frozen scorer; not scored)
Exponent column: the scorer's unweighted fit, with the recompute's weighted fit in brackets.
| d | s | L: σ_Γ (per event) | mean Γ/N | exponent of sd(Γ/N) |
|---|---|---|---|---|
| 3 | 0.5 | 6: 1.05e-4, 8: 1.12e-4, 10: 0.90e-4, 12: 1.01e-4 (24 each); 16: 0.48e-4 (4) | 0.0029 → 0.0017 (box tail) | −0.87 (weighted fit −0.65 ± 0.13; L 8–16, L16 only 4 samples) |
| 3 | 1 | 1.11e-3, 1.15e-3, 1.07e-3, 0.86e-3; L16 0.85e-3 | 0.0139 | −0.61 (weighted −0.61 ± 0.09) |
| 3 | 2 | 7.4e-3, 6.8e-3, 7.6e-3, 6.9e-3; L16 6.0e-3 | 0.0884 | −0.56 (weighted −0.52 ± 0.11) |
| 4 | 1 | L3: 1.33e-3 (8), L4: 1.93e-3 (12) | 0.021 → 0.015 | ratio L4/L3 1.45 ± 0.46 |
| 4 | 2 | L3: 1.84e-2, L4: 1.96e-2 | 0.157 → 0.156 | ratio 1.06 ± 0.26 |

Findings that set the forecasts:
1. In 3D the per-event noise σ_Γ is flat in N within errors (exponent of sd(Γ/N) near −1/2): the central-limit
   behaviour, no sign of cancellation at s = 1 and 2. s = 0.5 is the uncertain case: its L16 value (only 4 samples) is
   half the others, which pulls the unweighted exponent to −0.87. F1 at s = 0.5 is the forecast most at risk.
2. 4D: α_CVM = 8πG σ_Γ ≈ **2.1 at s = 1** and 5.4 at s = 2 (L4). That is about 100 times the α ≈ 0.01–0.02 the
   everpresent-Λ models use. Falling as ~s^1.3, α would reach 0.015 only at s ≈ 0.03 (regulators ~30× lighter than
   the cell scale): an extrapolation, reported but not scored.
3. 77–85% of the 4D sample-to-sample variance is explained by the sample's own counts of edges, triangles and higher
   cells (which still vary at fixed vertex count). Reported as a reading: a counting rule that fixed those counts too
   would remove much of this noise.
4. At s = 1 the 4D L3 box is only ~3 correlation lengths and its mean vacuum density is still moving (0.021 vs 0.015),
   so the 4D box test is scored at s = 2 only (mean density stable to 1%).

### Gates (before production; smoke-tested in development, all pass)
- G1 independent factorisations agree, relative ≤ 1e-9: 3D L6 coexact CHOLMOD route = full block-matrix SuperLU route;
  4D L3 CHOLMOD = SuperLU (the 4D block route is too slow, as in GC133E). Smoke test: 1.7e-16, 8.0e-16.
- G2 PV weights cancel Σc, Σcm², Σcm⁴ to ≤ 1e-12 (8.9e-16).
- G3 simplex volumes sum to L^d (complete periodic complex): 0.

### Frozen forecasts (scored by `src/exgc144_score.py`)
- **F1 (3D, the 1/√N law):** the fitted exponent of sd(Γ/N) against N lies in **[−0.65, −0.35]** for each of s = 0.5
  (L 8–16), 1 and 2 (L 6–16). A cancellation would give ≤ −0.75; long-range correlation ≥ −0.25.
- **F2 (4D, same law):** at s = 2, σ_Γ(L4)/σ_Γ(L3) lies in **[0.75, 1.33]** (1/N would give 0.56). s = 1 is reported only.
- **F3 (4D amplitude):** α_CVM(s = 1, L4) = 8πG σ_Γ lies in **[0.7, 6]**, i.e. far above the 0.01–0.02 of the
  everpresent-Λ models.
- **F4 (scale dependence):** α(s = 2)/α(s = 1) at 4D L4 lies in **[1.5, 5]** (α grows with s).
- Readings (not scored): mean Γ/N; skewness, kurtosis, largest |z| (heavy tails would mean slivers); share of variance
  explained by cell counts; the s at which α would reach 0.015 by power-law extrapolation.

### What each outcome would mean
- F1, F2 pass: the CVM's realised vacuum term fluctuates like 1/√N, so the CVM inherits the everpresent-Λ scaling (with
  the caveats in Step 1).
- F1 or F2 fails low (exponent ≤ −0.75 or ratio ≤ 0.75): the random substrate cancels its own vacuum noise; the CVM
  does **not** inherit the prediction and would predict Λ far below 10^-120.
- F1 or F2 fails high: long-range correlations; the CVM's Λ noise would be larger than Sorkin's.
- F3 pass: with regulators at the cell scale, the CVM's amplitude is ~100× what the cosmological fits allow (α ≈ 1 or
  more breaks the published models). Then the CVM inherits the scaling but not the observed size, unless s is small;
  that would be a constraint on the model, and worth saying plainly.
- F3 fail low (α < 0.7): closer to the cosmological range than development suggests.

### Recompute (`src/exgc144_recompute.py`, separate path)
Shares only the raw records and the masses with the scorer. PV weights by exact rational elimination; noise by median
absolute deviation and jackknife (not sample sd + bootstrap); exponent by weighted fit with jackknife errors and by a
two-point ratio; 8πG by numerical integration of the PV proper-time integral (dev: agrees with the closed form to
1e-11); W re-factorised with SuperLU instead of CHOLMOD for three production samples rebuilt from their seeds
(≤ 1e-9). Shared dependencies: the GC133E engine builds the complexes for both paths.

### Cost and stop rule
Measured with 4 workers: 3D per sample (three scales) L6 0.6 s, L8 2.9 s, L10 6.6 s, L12 18 s, L16 ~75 s; 4D L3 ~8 s,
L4 ~75 s (two scales). Production ≈ 40 × 104 s + 48 × 83 s ≈ 2.3 core-h; recompute ≈ 0.25. Jobs run round-robin over
sample index, so an in-run stop leaves every point with a similar count. In-run stop: ledger + 4 × 150 s reserve > 2.6.
Command: `MODELG_WORKERS=4 python src/exgc144_run.py gates`, then `... run 2.6`, then the scorer and the recompute.

### Development compute (outside the cap, disclosed)
About 2.1 core-h in the cloud: 0.68 core-h in the dev records, about 1.2 core-h lost timing four 4D L5 samples that
were stopped unfinished, and about 0.25 core-h on a 4D block-route gate attempt that was too slow and replaced.
