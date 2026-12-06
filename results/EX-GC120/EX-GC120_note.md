# EX-GC120 note — the induced G is the vacuum's entanglement per unit area

2026-12-06 | EXPLORATORY | Claude | PI CLOSED 2026-12-06 00:27 UTC ("close GC120") | [Plan](../../spec/EX-GC120_plan.md) (committed before the run) | PI go-ahead 00:11 UTC, cap 1.5 core-h; used **0.66 core-h** (25 records, in-run stop not reached), plus 0.08 core-h development. Cloud, Linux, Python 3.13.18, numpy 2.5.3. CVM, our construction.

## Result first

**S1, E3, E4 pass; E1 and E2 fail, both only for the M6 design.** The two designs that cancel the M⁴ ln M² term (M4ln, both) satisfy S/A = 1/4G with no fit: the vacuum's entanglement entropy per unit area across a plane matches the 1/4G measured from the induced stiffness in GC119 to **+3.7% (M4ln)** and **−1.6% (both)**. M6 misses by **+12.8%** against a 10% tolerance.

- **The miss is a lattice term that disappears in the continuum limit.** Halving all masses (μ = 0.05) brings every design to within 3.1% of the continuum value S/A = STr m² ln m²/(12π), and M4ln and both to within 0.4% (E3 pass). M6's deviation falls 4.8× (14.8% → 3.1%), about as μ².
- **Post hoc attribution.** A single-mass fit of the lattice entropy has an m⁴ ln m² term (coefficient −0.018 to −0.023) that the 4D engine's F(0) does not share. Through STr m⁴ ln m², which only M6 leaves non-zero, it predicts a 12–16% excess for M6 (measured 14.8%). The same fit gives the m² ln m² coefficient 0.0262–0.0269 per KS field, against 0.0265 in the continuum (1%).
- **Reading:** in the CVM, the induced 1/G and the vacuum's entanglement per unit area are the same quantity in the continuum limit, with both computed independently on different lattices. The vacuum stiffness found in GC108–119 is the entanglement of the counted vacuum across a surface.

## Scores (registered, not re-scored)

| | Prediction | Result | Verdict |
|---|---|---|---|
| S1 | N 28→40 < 1%; L 160→200 < 0.5% | ≤ 4e-8; 8e-9 | pass |
| E1 | weighted S/A within 10% of 4π F(0) for M6, M4ln, both (μ 0.1) | +12.8%, +3.7%, −1.6% | **FAIL** (M6) |
| E2 | S(μ .05)/S(μ .1) = 0.25 ± 8% | 0.2245 (−10.2%), 0.2416, 0.2545 | **FAIL** (M6) |
| E3 | \|S/cont − 1\| smaller at μ .05 than μ .1 | 14.8→3.1%, 3.0→0.4%, 2.1→0.4% | pass |
| E4 | cut parities agree to 2% | ≤ 3e-9 | pass |

Disclosed choices made in the scorer before scoring: primary S/A is the mean of the two cut parities at N 28; the L check ran at L 160 vs 200 for m = 0.05 (the plan said L 120 vs 200).

## Numbers (μ = 0.1 unless stated)

| Design | S_KS/A | 4π F(0) (GC119) | continuum | S/A at μ .05 (cont. ¼) |
|---|---|---|---|---|
| M6 | 2.980e-3 | 2.643e-3 | 2.596e-3 | 6.69e-4 (6.49e-4) |
| M4ln | 1.852e-3 | 1.785e-3 | 1.797e-3 | 4.47e-4 (4.49e-4) |
| both | 1.184e-3 | 1.203e-3 | 1.209e-3 | 3.01e-4 (3.02e-4) |
| tuned (post hoc design) | 2.448e-3 | 2.238e-3 | 2.219e-3 | 5.65e-4 (5.55e-4) |

## Limits

- Different regulators: the entropy comes from a Kogut–Susskind Hamiltonian lattice, F(0) from the 4D Euclidean Dirac–Kähler engine. The agreement is in the regulator-independent part; lattice corrections (here m⁴ ln m²) differ.
- PV entropies are formal (negative weights). Physical-only entropy is lattice-dominated (S/A ≈ 0.19 per field) and has no forecast.
- This shows that G is entanglement per area in the model. It does not derive the local rate field.

## Recompute

`src/exgc120_recompute.py`: an independent Hamiltonian built with Kronecker products and the ground-state projector from sign(H) reproduces the driver's S/A to 5e-12 (m 0.1, 0.5, N 8); PV weights re-solved by least squares reproduce the weighted ratios exactly (1.1278, 1.0374, 0.9837; μ ratios 0.2245, 0.2416, 0.2545). Shared: the record files.

## Files

`spec/EX-GC120_plan.md`, `src/exgc120_dev.py`, `src/exgc120.py`, `src/exgc120_score.py`, `src/exgc120_recompute.py`, `results/EX-GC120/records/` (25), `EX-GC120_results.json`, `EX-GC120_recompute.json`, `run.log`.
