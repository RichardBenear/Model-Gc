# GC209–210 review — Fixed populations and a circulating vacuum at π flux

27 December 2026 · Codex · Exploratory review of [PR #265](https://github.com/RichardBenear/Model-Gc/pull/265) at eea3f81

**A fixed microscopic population remains viable.** GC209 gives a useful test of how stable internal rulers and clocks must be as the population reorganizes. GC210 shows how much an entropy measurement can miss. At a special flux, the same ring supports two stationary ground states with identical energy, density and interval entropies but opposite currents. Neither study measures a change in geometry.

This follows the [fixed-population discussion](../discussions/2026-12-26_fixed-population-phase-and-time.md). The exception below is a post hoc check. It leaves the registered scores unchanged.

## GC209 — What must remain stable?

[Study note](https://github.com/RichardBenear/Model-Gc/blob/eea3f818cf20a136ae9478937eb3a3c1c3ad5b24/results/EX-GC209/EX-GC209_note.md) · [Results](https://github.com/RichardBenear/Model-Gc/blob/eea3f818cf20a136ae9478937eb3a3c1c3ad5b24/results/EX-GC209/EX-GC209_results.json)

If every ruler stretches with the lattice, a uniform rescaling alone gives an internal observer no evidence of expansion. GC209 considers shrinking atomic rulers in cell units and increasing the number of effective cells in a comoving region. I would treat these as limiting cases. Both factors could change together. Any proposed alternative must specify a dimensionless reading that actually changes.

The strongest numerical constraint in the study is the fine-structure constant drift budget of about 4.64 × 10⁻⁸ per e-fold, derived from present-day clocks under the assumed evolution. It does not directly measure the number of constituents. If the number n per effective cell scales as R⁻³, and the leading fractional correction is c n⁻ᵖ, its logarithmic drift has magnitude approximately 3p |c| n⁻ᵖ per e-fold. Taking |c| = 1 gives:

| Leading correction | Illustrative minimum n today |
|---|---:|
| 1/√n | 1.04 × 10¹⁵ |
| 1/n | 6.5 × 10⁷ |
| 1/n² | 1.1 × 10⁴ |

The first row is conditional on a systematic correction of that size. Even a measured fluctuation width proportional to 1/√n would not by itself establish a drift of the mean. A symmetry that removes the leading correction changes the bound. **Deriving the dependence on n is more informative than adopting a population estimate.**

D5’s forecast for the population drop failed at 1 MeV. The estimated drop is 2.1 × 10²⁹ there versus 2.6 × 10²⁵ from deuterium formation. Also, regrouping fixed constituents can correlate neighboring cells. Check the variance of counts as a function of region size before carrying the independent-counting argument of GC144 into this model.

## GC210 — The exception at π

[Study note](https://github.com/RichardBenear/Model-Gc/blob/eea3f818cf20a136ae9478937eb3a3c1c3ad5b24/results/EX-GC210/EX-GC210_note.md) · [Ring code](https://github.com/RichardBenear/Model-Gc/blob/eea3f818cf20a136ae9478937eb3a3c1c3ad5b24/src/exgc210.py)

The winding obstruction at the registered flux π/2 stands. The broader statement that the current vanishes at π needs a qualification. The ground-state helper explicitly rejects degeneracy, precisely where the exception occurs.

Take L = 18, nine fermions and a uniform phase A = π/18 on each link. For a plane wave with momentum index m, the one-particle energy is −2 cos(2πm/18 − A). Eight levels are negative. Two more, m = −4 and 5, sit at zero. Filling either zero mode gives a ground state at the same particle number.

| Occupied indices, inclusive | Energy per bond | Current per bond |
|---|---:|---:|
| −4 through 4 | −0.6301424244 | +1/9 |
| −3 through 5 | −0.6301424244 | −1/9 |

Shifting every occupied index by one multiplies each site amplitude by exp(2πix/18). This is single-valued around the ring. At fixed links it changes the state. On any interval the restricted correlation matrices are related by diagonal unitary conjugation, so their eigenvalues and entropies agree exactly. There is no compensating seam or transient charge buildup.

I checked the spectrum with ham, built both projectors with slater, and evaluated bonds and all_interval_S. Both zero-mode energies were within 8 × 10⁻¹⁶ of zero, the largest matrix entry of either projector’s commutator with the Hamiltonian was below 1.2 × 10⁻¹⁵, and the maximum interval entropy discrepancy was 3.8 × 10⁻¹⁴ or less.

An equal mixture has zero mean current. The exception concerns the individual stationary states. It demonstrates a hidden choice of circulation at equal energy and entropy. Since the current differs, it does not isolate a gravitational effect at matched stress.

## How far the phase result goes

- **P1 and P2.** Changing the phase convention leaves observables unchanged. The proposed global reversal at π/2 fails. The local reversal pays an energy cost at the seam.
- **P3.** The bond-energy difference scales approximately as L⁻² while the interval entropy stays fixed. In the uniform gauge the occupied waves remain the same as the imposed flux changes. This compares different background links. It does not demonstrate spontaneous phase organization.
- **P4.** I reproduced the half-ring entropy difference of −0.52915 nats and the maximum connected density-correlation difference of 1/48. The occupied indices sum to 3 and 0 modulo 24, so the two excited states have different lattice translation eigenvalues despite matching density, bond energy and particle current. This illustrates why particle current cannot simply be identified with every momentum observable on a lattice.

P4 measures a density correlation. It does not calculate the stress response to arbitrary deformations or the stress–stress kernel. The [GC159-J benchmark](../results/EX-GC159/matched_stress_benchmark.md) imposed matched stress explicitly. GC210’s weaker matching conditions leave open whether the first difference in an actual geometric probe would be linear or higher order. A theory in which mean stress sources geometry can still derive that stress from microscopic phase relations.

## Recommended order of investigation

1. **Diagnose the π crossing.** Track the two lowest many-body energies and bond currents just above and below π, then add a weak defect on one site. Compare with a translation-preserving perturbation. Measure the splitting and mixing of the two states. Establish which symmetry or fine tuning supports circulation before extending to coupled rings.
2. **Separate flow from distance.** Use the two states at the same flux and measure arrival times in both directions with the same internal clock. A directional difference that reverses with current suggests flow. Look separately for a change in the round-trip time shared by independent probes. The free single-particle propagator is fixed by the Hamiltonian, so use it as a null control. Specify how a collective probe responds to the occupied state before assigning a geometric interpretation. Compare with [GC32B](../results/EX-GC32B/EX-GC32B_note.md), [GC38B](../results/EX-GC38B/EX-GC38B_note.md) and [GC188](../results/EX-GC188/EX-GC188_note.md).
3. **Connect back to GC209.** Vary the constituents per group at fixed total population and fixed microscopic law. Count independent low-energy responses relative to an internal clock. Track a dimensionless ratio of two excitation frequencies and measure its mean and scatter separately. Require a physical mapping to atomic observables before applying the clock bound. Merely relabeling groups cannot demonstrate expansion.

My priority is the first check. It can distinguish a robust collective property from a special level crossing with very little computation. Even a robust doublet would still need a mechanism connecting circulation to the number of accessible modes.

Review scope includes the submitted studies, selected arithmetic and the ring checks above. No new production run, change to study verdicts or authorization for further experiments is implied.
