# EX-GC217 — Prepared phase order stays high locally and globally through 2,048 sites

2026-12-27 · Codex · EXPLORATORY · [Plan frozen at 88f63cf](../../spec/EX-GC217_plan.md) · [Scores, ranges and verification](scores.json) · [Example large run](n2048_s0.json)

**All 16 nearly aligned networks maintained high phase agreement at coupling g = 8.** From 32 to 2,048 sites the median global amplitude order changed from 0.99840 to 0.99808. On the largest graphs nearby and distant phase agreement differed by about 0.001. With the nonlinear term switched off, distant agreement fell to 0.229. There was no crossover to isolated coherent regions in the strong-interaction runs over this window.

The guarantee for *every individual site* disappeared much earlier. The sufficient condition from [GC216](../EX-GC216/EX-GC216_note.md) certified no phase slips on all four 32-site samples and none of the larger ones. Failing this inequality does not show that slips occurred. The weaker guarantees for network averages remain informative.

## Comparison

Medians over four independently drawn graphs of each size, after first averaging each run from t = 100 to 200. Global R is the magnitude of the mean complex amplitude with total norm N. Global phase order uses unit phasors instead. The three pair columns average cosines of phase differences. Edges are actual neighbors. Near includes every pair at distance 0.75 to 1.25 in fixed density units, whether linked or not. Far includes all pairs at least one box side apart.

| Sites | Coupling | Global R | Global phase | Edges | Near | Far |
|---:|---|---:|---:|---:|---:|---:|
| 32 | g = 8 | 0.9984 | 0.9986 | 0.9975 | 0.9974 | 0.9969 |
| 128 | g = 8 | 0.9980 | 0.9983 | 0.9971 | 0.9970 | 0.9959 |
| 512 | g = 8 | 0.9981 | 0.9983 | 0.9972 | 0.9971 | 0.9960 |
| 2,048 | g = 8 | 0.9981 | 0.9983 | 0.9972 | 0.9970 | 0.9960 |
| 32 | Linear | 0.9056 | 0.9660 | 0.9442 | 0.9444 | 0.9153 |
| 128 | Linear | 0.7794 | 0.9025 | 0.8699 | 0.8708 | 0.7425 |
| 512 | Linear | 0.6445 | 0.7919 | 0.7747 | 0.7744 | 0.5526 |
| 2,048 | Linear | 0.4033 | 0.6080 | 0.6354 | 0.6354 | 0.2295 |

On the 2,048-site samples late R ranged from 0.99802 to 0.99812 and far agreement from 0.99596 to 0.99618 at g = 8. The median fraction of edge observations below 0.95 was 0.0114%. The worst single edge reading there was 0.8822. High averages allow local excursions.

## What was held fixed

The prior search covered 398 catalog entries. [GC30B](../EX-GC30B/EX-GC30B_note.md) studied common speeds, [GC188](../EX-GC188/EX-GC188_note.md) heating, [GC193](../EX-GC193/EX-GC193_note.md) decay, [GC215](../EX-GC215/EX-GC215_note.md) beats, and GC216 coherence up to 32 sites. Here the change is a fixed-density size series with both fixed-distance and system-scale measurements.

We retained GC216’s classical Hamiltonian. For one complex amplitude z per site and ρᵢ = |zᵢ|²,

$$
H=z^\dagger Lz+\sum_i \epsilon_i(\rho_i-1)+\tfrac g2\sum_i(\rho_i-1)^2,\quad
i\dot z_i=\partial H/\partial z_i^* .
$$

L is the unweighted graph Laplacian divided by mean degree. Each sample has N uniform points in a four-dimensional cube of volume N. The Voronoi cells are clipped to the walls. Only cells sharing a face interact. The centered uniform detuning, unit initial densities and initial phase pattern are identical across each graph’s two arms. Rescaling small random deviations gives H/N = 0.00082. There is no damping or subsequent realignment. The whole graph starts nearly aligned. This tests retention, not formation of a common phase or the speed of its transmission.

## What remains true beyond the observation window

Write b = H/N + mean(ε²)/(2g). Completing the square bounds z†Lz/N by b and bounds the RMS deviation of density from one by h = √(2b/g) + RMS(ε)/g. With λ₂ the first positive eigenvalue of L, the GC216 global guarantee is R² ≥ 1 − b/λ₂. Excluding any site crossing 90 degrees from the mean needs the stronger Nb < λ₂.

There is also a local guarantee independent of λ₂. Write uᵢ for the unit phase of zᵢ. The RMS edge difference of z is at most √(2b). At each site |uᵢ−zᵢ| ≤ |1−ρᵢ|. Bounding the edge differences of this correction by its endpoint values gives

$$
\langle\cos(\theta_i-\theta_j)\rangle_{edges}
\ge 1-\tfrac12\left(\sqrt{2b}+2\sqrt{d_{max}/\bar d}\,h\right)^2 .
$$

This controls the edge mean for exact evolution, with an arbitrary unit phase allowed at zero amplitude. It does not bound each link, the fixed-distance shell or far pairs individually. The maximum-to-mean degree ratio still matters.

| Sites | Median λ₂ | Lowest certified R | Lowest certified edge mean | No-slip certificates |
|---:|---:|---:|---:|---:|
| 32 | 0.3622 | 0.9906 | 0.9526 | 4/4 |
| 128 | 0.2124 | 0.9843 | 0.9428 | 0/4 |
| 512 | 0.1142 | 0.9738 | 0.9483 | 0/4 |
| 2,048 | 0.0589 | 0.9462 | 0.9437 | 0/4 |

Bounds are rounded down. As λ₂ decreases, variations spanning the box can cost less energy than local misalignment. The simulation did not show substantial growth of such variations; the inequality leaves more room for them.

## Frozen checks and reproducibility

- **A passed.** Both global means exceeded 0.95 on 4/4 at every size. Median paired R gain on the largest samples was 0.5948.
- **B passed.** Both local means exceeded 0.98 on 4/4 at every size. Largest-size median paired near minus far was 0.001015.
- **C passed.** The gap declined, the strongest certificate failed at 2,048 as forecast, and the edge bound exceeded 0.90 throughout.
- **D passed.** Maximum sampled errors per site were 6.63 × 10⁻⁶ in energy and 3.63 × 10⁻¹³ in norm. Seed zero at each size used a half-step rerun and an extension. Across late R and near agreement the largest half-step change was 3.63 × 10⁻⁶ and largest change to the [300,400] window was 7.16 × 10⁻⁵ or less. Independent adaptive integration at t = 2 agreed within 0.000618 in site amplitude.

Run [python src/exgc217.py](../../src/exgc217.py) then [python src/exgc217_recompute.py](../../src/exgc217_recompute.py) from the repository root with NumPy and SciPy. The main solver uses a symmetric split with exact onsite phases and an eighth-degree Taylor approximation for linear propagation, step 0.02, sampling every 0.5. Files nN_sS.json retain input identifiers, t = 2 fields, summaries and every tenth time unit of R, phase, edge, near and far. Independent clipping used all halfspaces at N = 32 and a radius criterion on the larger seed-zero graphs. Edge counts matched and spectral gaps agreed within 3 × 10⁻¹⁶. DOP853 independently evolved the four seed-zero starts. The remaining large graphs have no independent time integration.

## Limits and next discriminator

A 64-fold population increase here enlarges the box side by only 2.83 times. Median mean degree increased from 13.7 to 28.4 as boundary effects changed. With four samples per size these results cannot establish infinite-volume order. The clock is auxiliary and the four coordinates describe the interaction graph. No physical vacuum or quantum clock has been established.

A useful next check would put a smooth phase difference across the box at the same energy density as the jittered states, then follow the longest mode over several of its own periods. This tests whether coherence depends on how little energy the initial state placed in the slowest patterns. A Hamiltonian system could retain the imprint of that preparation without losing local alignment.
