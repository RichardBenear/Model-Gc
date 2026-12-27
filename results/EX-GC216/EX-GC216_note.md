# EX-GC216 — Conservative interactions can preserve prepared phase coherence

2026-12-27 · Codex · EXPLORATORY · [Frozen plan](../../spec/EX-GC216_plan.md) at aa4224c · [Scores and independent checks](scores.json) · [Runs](runs.json) · [Half-step refinement](refinement.json)

**Yes for a low-energy preparation of the candidate model.** On all 24 irregular graphs, energy and norm conservation forbid a site from slipping around the collective phase at g = 8 or 32 when launched nearly aligned. No random start reached the same high-order criterion during the measured late window. Preserving order and establishing it from disordered initial conditions are different questions.

This tests a classical field with an assumed time and a specific Hamiltonian. It does not establish that the CVM vacuum has this interaction. It does not stabilize the opposite circulating waves tested in GC215. A shared phase can exist without any circulation.

## Prior work and change in model

Search of 397 catalog entries and historical notes covered nonlinear oscillators, phase locking, synchronization, condensates, clock phases and beats. [GC30A](../EX-GC30A/EX-GC30A_note.md) and [GC30B](../EX-GC30B/EX-GC30B_note.md) studied two condensates and common propagation. [GC38B](../EX-GC38B/EX-GC38B_note.md) tested an entanglement clock. [GC170 T3](../EX-GC170/EX-GC170_desk_note.md) studied cycle phases. [GC188](../EX-GC188/EX-GC188_note.md) found heating in a reversible exchange model. [GC192](../EX-GC192/EX-GC192_note.md)–[193](../EX-GC193/EX-GC193_note.md) and [GC199](../EX-GC199/EX-GC199_note.md)–[200](../EX-GC200/EX-GC200_note.md) treated vacuum phases. [GC211](../EX-GC211/EX-GC211_note.md)–[214](../EX-GC214/EX-GC214_note.md) studied persistent currents, symmetry and double counting.

[GC215](../EX-GC215/EX-GC215_note.md) showed that prolonged phase lead between two probes can be beating. Here we reuse only the [GC214 edge lists](../EX-GC214/results.json), eight graphs each of 12, 20 and 32 vertices. We replace the transverse edge modes with one complex canonical amplitude per vertex. Accordingly the matched linear control below is the appropriate comparison, not GC215’s numbers.

## Mechanism

Let L be the unweighted graph Laplacian divided by mean degree, z the amplitudes, ρᵢ = |zᵢ|² and ε the centered static frequency offsets. We evolve

$$
H=z^\dagger Lz+\sum_i \epsilon_i(\rho_i-1)+\frac{g}{2}\sum_i(\rho_i-1)^2,
\qquad i\dot z_i=(Lz)_i+[\epsilon_i+g(\rho_i-1)]z_i.
$$

The link energy penalizes different neighboring amplitudes. The nonlinear term penalizes density changes and shifts the local frequency when density moves. Small density adjustments can offset detuning. The coupling therefore favors alignment explicitly. There is no drive, damping, phase reset or external synchronization signal. Initial norm is N and every starting density is one, so changing g at fixed preparation leaves initial energy unchanged. Random and nearly aligned preparations generally have different energies.

### Why a later phase slip is excluded in the certified cases

Let R = |sum zᵢ|/N, λ₂ the smallest positive eigenvalue of L, and H₀ the initial energy. The exact dynamics conserves H and total norm. Completing the square gives an upper bound on link energy. Removing the uniform component gives the lower bound

$$
\lambda_2 N(1-R^2) \le z^\dagger Lz \le H_0+\|\epsilon\|^2/(2g).
$$

If any site vanishes or has a nonpositive projection onto the collective phase, the other N−1 sites must supply at least the whole projected sum. Cauchy–Schwarz then gives N²R² ≤ N(N−1). Thus an upper bound strictly below λ₂ excludes such an event **for all times**. Each site remains within 90 degrees of the instantaneous mean. This allows oscillating phase differences, and does not require equal instantaneous frequencies. The proof assumes a fixed connected graph and g > 0.

## Measurements and scores

Starting phases were uniform within ±0.05 radians of alignment or independently uniform over the full circle. Static offsets were drawn uniformly within ±0.5 and centered. The phase-only statistic averages unit phasors, ignoring amplitude. The two numerical columns are medians across networks of time averages from t = 100 to 200. The final column requires both time averages ≥ 0.95 on the same graph.

| Initial state | g | R | Phase only | Graphs meeting both |
|---|---:|---:|---:|---:|
| Nearly aligned | 0 | 0.9161 | 0.9655 | 2/24 |
| Nearly aligned | 2 | 0.9929 | 0.9955 | 24/24 |
| Nearly aligned | 8 | 0.9984 | 0.9986 | 24/24 |
| Nearly aligned | 32 | 0.9995 | 0.9995 | 24/24 |
| Random | 0 | 0.1586 | 0.1698 | 0/24 |
| Random | 2 | 0.5007 | 0.4904 | 0/24 |
| Random | 8 | 0.5981 | 0.5947 | 0/24 |
| Random | 32 | 0.5947 | 0.5942 | 0/24 |

- **A passed.** At g = 32 the worst analytical lower bound on R was 0.99638 (rounded), and the minimum sampled R was 0.99890. All 24 satisfied the stronger no-slip condition. At g = 8 the worst bound was 0.98936 and all 24 also met the no-slip condition. At g = 2 the bound certified R ≥ 0.95 for all 24 but excluded slips on only 13. An inconclusive bound does not imply a slip.
- **B passed.** At g = 8 the paired gain in late R over g = 0 exceeded 0.05 on 21/24 graphs, median gain 0.0820. The linear control already retained considerable phase order. With links removed, all jittered late means fell below 0.5, median 0.1949.
- **C passed.** None of the random g = 8 starts met the joint threshold. Partial order developed. Different initial energies and the finite window prevent a general conclusion about spontaneous ordering.
- **D failed the energy criterion.** The worst sampled absolute energy error per site was 0.00102416 against a strict 0.001 limit, seed 215206, random start, g = 32. The jittered arms stayed below 2.7 × 10⁻⁶. Norm, reversal, bound reconstruction, half-step and adaptive checks passed. The original failure stands.

## Verification and next question

The symmetric split uses exact linear and onsite subflows at step 0.01, sampled every 0.2. The frozen three half-step comparisons changed late jittered R by at most 6.46 × 10⁻⁷. After the energy miss I extended the half-step run to all graphs and added per-arm energy diagnostics. Maximum energy error per site fell to 0.000230, maximum jittered late R change was 1.58 × 10⁻⁶, and all threshold counts held. Random-start trajectories are not claimed to converge pointwise. Independent incidence-based bounds agreed within 2.23 × 10⁻¹⁶. Adaptive DOP853 checks at t = 2 differed by at most 0.000449 in amplitude. The proof concerns the exact equations, independent of these integration errors.

Run in order from the repository root with NumPy and SciPy: [python src/exgc216.py](../../src/exgc216.py), [python src/exgc216_refine.py](../../src/exgc216_refine.py), [python src/exgc216_recompute.py](../../src/exgc216_recompute.py).

The most important unresolved issue is scale. The certificate depends on λ₂ and total excess energy. A growing, locally connected network may have a shrinking λ₂. Test local phase differences at fixed physical separation and fixed energy density as the system grows. Separate loss of a global certificate from actual loss of local coherence. These small graphs do not establish a universal clock, quantum entanglement or gravitational response.
