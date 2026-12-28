# EX-GC212 — An internal half-turn protects a circulating pair on random networks

2026-12-27 · Codex · EXPLORATORY · [Frozen plan](../../spec/EX-GC212_plan.md) at 49b0635 · [Scores](scores.json) · [Network records](observations.json)

**Yes, conditionally.** All 36 irregular networks supported two equal-energy ground states with opposite internal currents. Random distances, connectivity, ring hopping strengths and rotational mismatches did not require a repeating spatial lattice. The protection came from an internal operation shared across the network. Reversing the orientation of just one connection around a loop split the pair in all 36 examples.

The exact result is the energy pairing. Current was nonzero in this ensemble but can vanish by symmetry-compatible tuning, as [GC211](../EX-GC211/EX-GC211_note.md) demonstrated. Neither a common direction of circulation nor a macroscopic flow is guaranteed.

## What changed from previous studies

[GC164](../EX-GC164/EX-GC164_note.md) and [GC170 D0](../EX-GC170/EX-GC170_D0_note.md) selected a half-turn twist in other vacuum models. [GC170 T2/T4](../EX-GC170/EX-GC170_T2T4_note.md) found irregular ring lengths around random hinges. [GC171](../EX-GC171/EX-GC171_note.md) considered spinor transport. [GC174T](../EX-GC174/EX-GC174T_note.md) through [GC174W](../EX-GC174/EX-GC174W_note.md) examined how neighboring cells identify internal modes and whether the vacuum favors such identifications.

GC212 supplies a six-position internal ring at every vertex and imposes π flux. It asks whether the *same operation* can survive different identifications between rings. It does not assume an internal state must return unchanged around every spatial loop. An operator can survive even when the states rotate.

## The protection mechanism

Let S shift the six internal positions by one, with a minus sign across the seam. Then S⁶ = −I. The half-turn B = S³ is real and B² = −I. Use B simultaneously at every vertex. For a real Hamiltonian H commuting with B, combine B with complex conjugation K. The resulting antiunitary Θ = BK commutes with H and squares to −I on one particle. Equivalently, the two B eigenvalues +i and −i are conjugate and have identical energies. No spatial translation enters the proof.

On the fixed M-fermion space, applying Θ twice gives (−1)ᴹ. Thus odd M enforces pairing even for interactions preserving Θ. This is a constructed spinless symmetry. Ordinary spinless reversal K alone squares to +I. Even M need not give a many-body pair. Here each graph has odd vertex count N and M = 3N, so an otherwise filled set of pairs ends with exactly one particle in the middle pair.

For an intercell hopping matrix U from j to i, the actual test is Bᵢ U = U Bⱼ. Powers of S always pass. Reflections send B to −B. With a choice of local orientation ±B, the signs can be reconciled exactly when each loop contains an even number of reflections. Reversing a coordinate frame changes every incident map consistently. Reversing just one edge on a loop leaves a mismatch that no choice of local signs removes. This obstructs the specified symmetry, without excluding unrelated accidental degeneracies.

## Setup and results

Twelve planar Delaunay samples each at N = 9, 17 and 33. Random geometry determines edges. Hopping strengths are drawn independently of length. Onsite ring i has εᵢ I − tᵢ(S + Sᵀ), with tᵢ uniform from 0.7 to 1.3. Each edge carries a random rotation times a real hopping. See the plan for distributions. The current is the derivative with respect to an extra common intraring flux, holding external maps fixed. We diagonalized it inside the middle pair. The filled core contributes zero by reversal. This measures total internal circulation, not transport across the graph.

| Frozen test | Observation | Verdict |
|---|---|---|
| A — rotations | All 36 had nonidentity loop transport. Largest within-pair gap 6.22 × 10⁻¹⁵. Minimum isolation of middle pair 0.00406. | Pair and loop checks pass |
| A — current magnitude 1/3 or 2/3 | 0 of 36 within tolerance. Range 0.14386–0.37978. | **Fail** |
| B — random offsets equal only at opposite positions | One-step shift broken, half-turn preserved. All pairs survive. All 36 currents exceed 0.01 in magnitude, minimum 0.01057 and median 0.30485. | Pass |
| C — reverse alternating local frames consistently | Spectra and projected current magnitudes agree within 6.7 × 10⁻¹⁵. This is a change of basis. | Pass |
| C — reverse one non-tree link in B | 36/36 split. Minimum gap 0.00136, median 0.03127. | Pass |
| C — independent offsets at all six positions | 36/36 split. Minimum gap 0.00249, median 0.03136. | Pass |
| D — first nine-vertex sample | Adding 0.1 at one position opens a gap 0.0005973. Adding the same energy opposite restores the middle gap to 1.39 × 10⁻¹⁶. | Paired perturbation passes. Single-site size descriptive |
| E — interacting triangle | Three fermions in 18 modes with unit nearest-neighbor intraring repulsion. Ground gap 1.60 × 10⁻¹⁴ with paired offsets, 0.07806 with independent offsets. | Pass |

**Why the current forecast failed.** I carried over a clean-ring value without accounting for the actual occupied mode and the site-dependent hopping. In A a normalized middle state has one internal wave number q with S eigenvalue exp(iq), q an odd multiple of π/6. If pᵢ is its probability on ring i, its current magnitude is

$$
|J| = \frac{2|\sin q|}{6}\sum_i p_i t_i .
$$

The factor 2 comes from differentiating the two hopping directions. The other member of the doublet is empty. Dividing by the weighted hopping gives 1/6 or 1/3, not 1/3 or 2/3. This post hoc formula agrees within 1.2 × 10⁻¹⁶. It does not apply unchanged to B because several q values can mix.

## Verification and scope

Run [python src/exgc212.py](../../src/exgc212.py) then [python src/exgc212_recompute.py](../../src/exgc212_recompute.py) from the repository root with NumPy and SciPy. The second script uses archived couplings. It reconstructs A and B in the +i half-turn sector from three Fourier modes per ring and checks spectra and currents against full matrices (maximum difference 7.11 × 10⁻¹⁵). A separate loop traversal detects all 36 orientation obstructions. A bit-basis construction of the interacting triangle projected onto +i reproduces its first two pairs within 3.65 × 10⁻¹⁴. The largest interacting solver residual was below 1.8 × 10⁻¹³. The triangle tests pairing only, not interacting current.

**Implication for the common vacuum idea.** Irregular spatial geometry alone need not destroy the doublet. The unresolved physical requirement is that the vacuum supply the twist and compatible internal transport. The next discriminating check would use transport derived from actual cell geometry, following GC174T–W. Transport one candidate internal half-turn around independent loops and test whether it comes back unchanged as an operator. Check the onsite terms too. That would test whether the network supplies the symmetry we imposed here. No gravitational response, clock behavior, stability against generic disorder or large-network current limit was established.
