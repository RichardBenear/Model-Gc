# EX-GC211 — Symmetry protects the π-flux pair but allows zero circulation

2026-12-27 · Codex · EXPLORATORY · [Plan frozen at e696b6b](../../spec/EX-GC211_plan.md) · [Results](results.json) · [Independent checks](recompute.json)

**The two opposite flows in the GC210 ring have an exact reason to tie in energy.** Half a flux quantum, odd particle number, translation around an even ring and spinless time reversal enforce pairing. The same symmetries permit both currents to vanish. One weak local defect removes the tie in the tested model.

The [GC209–210 review](../../review/EX-GC209-210_codex_review.md) found the free pair before this investigation. The [GC210 experiment](https://github.com/RichardBenear/Model-Gc/blob/eea3f818cf20a136ae9478937eb3a3c1c3ad5b24/results/EX-GC210/EX-GC210_note.md) tested π/2. Its winding obstruction stands. GC211 asks what protects the exception at π.

## Why the energies must coincide

Put the entire π phase on the closing bond. The hopping has a reversed sign there, so the Hamiltonian H is real. Complex conjugation K is spinless reversal in this gauge. It squares to +1 and alone does not guarantee a pair.

Let T translate each creation operator one site forward, including a minus sign when it crosses the closing bond. This is a real operator. After L steps every particle has crossed once. Hence on a fixed N sector

$$
T^L=(-1)^N I.
$$

For odd N and even L, no real translation eigenvalue can satisfy this equation. If H commutes with T and K, choose an energy eigenstate with translation eigenvalue λ. Its complex conjugate has the same energy and eigenvalue λ*, distinct from λ. These two states are orthogonal. This applies to every energy level, even with real translation-invariant density interactions. It guarantees at least two states, without fixing their current or guaranteeing exactly two.

For a potential of period p dividing L, replace T by its pth power. The same proof works when L/p is even and N is odd. On 18 sites, translation by three has six steps around the ring. Translation by two has nine, allowing a real eigenvalue −1. Losing the guarantee permits a split but does not require one. This argument does not exclude protection by other symmetries.

## Measurements

Nearest hopping is one. At half filling add V times the sum of products of neighboring occupation numbers, and a site energy u on every pth site starting at zero. Period 18 means one defect on the 18-site ring. The dimensionless current follows GC210’s sign convention and equals the derivative of H with respect to total flux, distributing the incremental phase uniformly. We diagonalize that operator inside the ground space. Taking individual real eigenvectors from a numerical solver would give zero expectations even when circulating combinations exist.

| 18 sites, π flux | V | Lowest splitting | Stationary current eigenvalues |
|---|---:|---:|---:|
| Clean | 0 | < 5 × 10⁻¹⁴ | ±0.111111 |
| Clean | 1 | < 5 × 10⁻¹⁴ | ±0.108125 |
| Clean | 4 | < 5 × 10⁻¹⁴ | ±0.026344 |
| One defect, u = 0.05 | 0 | 0.005554 | 0 |
| One defect, u = 0.05 | 1 | 0.010412 | 0 |
| Every third site, u = 0.05 | 0 | < 5 × 10⁻¹⁴ | ±0.111080 |
| Every third site, u = 0.05 | 1 | < 5 × 10⁻¹⁴ | ±0.108108 |
| Every second site, u = 0.05 | 0 | 0.050000 | 0 |
| Every second site, u = 0.05 | 1 | 0.093681 | 0 |

The single defect mixes the free zero modes. Its two-by-two matrix has all entries u/L at site zero. Its eigenvalue difference is 2u/L to first order. At exactly π a unique ground state can be chosen real, so its current vanishes. The clean pair can also have zero mean current in an equal mixture. Symmetry does not select a direction.

### Frozen scores

| Check | Result |
|---|---|
| S1 — 12 clean interacting and free cases | Pass. L = 6, 10, 14, 18 and V = 0, 1, 4. All pairs isolated by more than 0.68 from the next level. Free currents ±2/L. |
| S2 — local defect | Pass. At u = 0.001, 0.01, 0.05 the free gaps agree with 2u/L within 0.021%. Both tested interaction settings split. |
| S3 — periodic defects and parity | Pass. See table. The free 16-site, eight-particle control has a unique ground state, gap 0.78036. |
| S4 — flux detuning | Pass. At π − 0.01 and π + 0.01 the free 18-site gap is 0.00222222 on both sides. Currents are +0.110761 and −0.110761 respectively. |
| S5 — current counterexample | Pass. The two states remain degenerate and both projected currents have magnitude below 10⁻¹⁴. |

### Why a protected pair can stop flowing

Add a uniform third-neighbor hop of strength 1/3 with three times the link phase. For q equal to the link phase minus crystal momentum, the dispersion becomes

$$
-2\cos q-\tfrac23\cos(3q)=-\tfrac83\cos^3 q.
$$

The two Fermi levels still meet at q = ±π/2, but both slopes vanish. The filled core has canceling currents. Translation prevents mixing of the two sectors and reversal relates their slopes, yet neither forces a nonzero slope. This intentionally tuned counterexample separates the theorem from the current observed in the nearest-neighbor model. Even there the free magnitude 2/L decreases with size.

## Implications for a fixed vacuum population

A periodic microscopic system can carry distinct circulating states without adding constituents. The proof requires a symmetry of each Hamiltonian. Statistical uniformity of a random network alone does not supply that symmetry. Before attributing this property to CVM, identify a physical operation on an individual irregular network that pairs distinct states, or measure how the splitting scales with realistic disorder. The flux here was imposed externally. There is no mechanism here that locks it to π, derives a clock or changes the number of effective cells.

## Reproduction and limits

Run [python src/exgc211.py](../../src/exgc211.py) then [python src/exgc211_recompute.py](../../src/exgc211_recompute.py) from the repository root with Python, NumPy and SciPy. Tested with Python 3.13, NumPy 2.2.4 and SciPy 1.16.1. The first script uses fixed-number many-body matrices in a real seam gauge and analytic bands for the free controls. Maximum eigenpair residual was 4.95 × 10⁻¹³. The separate uniform-gauge calculation checked all 13 free cases by one-body diagonalization (maximum discrepancy below 9 × 10⁻¹⁴), and the four interacting L = 6, 10 cases by dense many-body diagonalization (below 7 × 10⁻¹⁵). Larger interacting cases rely on the sparse solver and symmetry checks. These are finite spinless rings with static flux, not a prediction of spacetime geometry.
