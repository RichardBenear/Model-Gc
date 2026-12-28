# EX-GC215 — Can one field support two measurable phase directions?

2026-12-27 · Codex · EXPLORATORY · [Frozen plan](../../spec/EX-GC215_plan.md) at eb7a363 · [Measurements](results.json) · [Independent verification](recompute.json)

**Yes on the periodic control ring, no persistent pair on the 24 random networks tested.** One real field can have independent clockwise and counterclockwise waves if it has two independent spatial patterns at the same frequency. On the random networks, nearby frequencies could imitate steady circulation for many cycles before the measured orientation reversed.

The distinction is between what a vacuum can support when probed and what the vacuum does spontaneously. We used the [GC214](../EX-GC214/EX-GC214_note.md) spatial data as a quadratic oscillator model with an assumed auxiliary time. Its undriven quantum ground state is unique and carries no mean circulation. The measurements below concern excitation and response. They do not establish two directions of time or derive real-time CVM dynamics from a four-dimensional Euclidean complex.

## Prior work and new question

The catalog search covered 396 entries plus historical notes and the [GC210 submission](https://github.com/RichardBenear/Model-Gc/blob/eea3f818cf20a136ae9478937eb3a3c1c3ad5b24/results/EX-GC210/EX-GC210_note.md). [GC30A](../EX-GC30A/EX-GC30A_note.md) and [GC30B](../EX-GC30B/EX-GC30B_note.md) began with two condensates. [GC38B](../EX-GC38B/EX-GC38B_note.md) examined entanglement as a clock. [GC170 T3](../EX-GC170/EX-GC170_desk_note.md) examined deformation cycles. [GC188](../EX-GC188/EX-GC188_note.md) tested phase exchange. [GC192](../EX-GC192/EX-GC192_note.md)–[193](../EX-GC193/EX-GC193_note.md) and [GC199](../EX-GC199/EX-GC199_note.md)–[200](../EX-GC200/EX-GC200_note.md) examined accumulated vacuum phases. [GC211](../EX-GC211/EX-GC211_note.md)–[212](../EX-GC212/EX-GC212_note.md) studied stationary currents. [GC213](../EX-GC213/EX-GC213_note.md) and GC214 examined geometric pairing.

GC214's simple spectra already anticipated the persistent-mode result. GC215 adds a canonical count, a two-probe observable, an observation-time test and a control with genuine opposite propagation in one field.

## Counting once

After removing gradient directions use unit masses and H = (pᵀp + qᵀAq)/2 with positive transverse stiffness A. A mode of frequency ω uses two real initial data q and p. Equivalently one complex amplitude z = (√ω q + i p/√ω)/√2 evolves as exp(−iωt). Its conjugate is fixed by z. Reversing p changes the initial phase but supplies no second independently adjustable wave at that frequency.

For a simple frequency the positive-frequency probe pattern is one real vector times a complex amplitude. Two position-like readings trace a line. A momentum reading can give an ellipse with a position reading, but its sense is fixed by the equations. A free choice between two directions requires additional structure.

More generally, for any time-independent quadratic observable odd under p → −p, write Q = qᵀM p. Then dQ/dt = pᵀM p − qᵀMAq. Conservation for every initial condition requires M skew and MA = AM. A frequency of multiplicity m therefore contributes m(m−1)/2 generators. Simple frequencies contribute none. This is an exact statement for this reciprocal harmonic model. It does not exclude nonquadratic observables, different evolution laws or open scattering channels.

## How the two probes work

Use the normalized triangle circulations y = Cq, with C the weighted curl, restricted to transverse coordinates. Its nonzero singular values are the frequencies. This probe family sees every retained mode. Measure the signed area rate

$$
D=y_1\dot y_2-y_2\dot y_1.
$$

The sign depends on the ordering and orientation of the probes. Reversal with those conventions held fixed is observable. On an irregular network D measures phase lead and lag between readings. It is not by itself a spatial energy current.

On each graph take the closest two frequencies a < b by relative spacing and choose the two triangle rows maximizing the absolute normalized two-mode determinant. This favors detection. Excite the two modal coordinates as (cos at, ±sin bt). For their two-by-two readout matrix P the exact answer is

$$
D_\pm(t)=\pm\det(P)\left[\frac{a+b}{2}\cos((b-a)t)+\frac{b-a}{2}\cos((b+a)t)\right].
$$

The reported slow component drops the sum-frequency term analytically. The raw signal need not vanish at precisely the slow null. For unequal frequencies both terms have zero infinite-time mean. For equal frequencies a full-rank P gives two constant opposite readings. Opposite launch phases at unequal frequencies are different preparations of a beating signal, not two conserved directions.

## Results

All frozen checks passed. These are deterministic checks, including consequences of the chosen harmonic dynamics.

| GC214 points per sample | Samples | Fewest cycles to first slow null | Median | Most |
|---|---:|---:|---:|---:|
| 12 | 8 | 25.9 | 39.5 | 142.4 |
| 20 | 8 | 119.2 | 275.3 | 922.7 |
| 32 | 8 | 444.8 | 903.6 | 3,129.5 |

- **Count.** All 2,531 positive modes across 24 samples were simple at all three tolerances. Minimum within-sample relative spacing was 7.99 × 10⁻⁵. No independent partner arose from introducing momentum.
- **Beats.** All 24 selected pairs gave opposite initial signs, a slow null at a quarter beat, and reversal at half a beat. Time is expressed in cycles of the mean frequency. The smallest selected normalized minor was 0.167. We did not model detector noise or the cost of preparing these modes.
- **Selection effect, post hoc.** The first null for the two lowest frequencies occurred after 1.65–27.82 cycles, median 5.69, versus 275.32 for the closest pair. The longest example used modes 145 and 146 of 192. The table does not show increasingly stable long-wavelength circulation. Larger spectra give more chances to find small spacings.
- **Positive control.** The 18-site periodic real chain with unit springs and onsite stiffness has independent sine and cosine spatial modes at ω = 1.058591. They combine into waves traveling either way. Sites 0 and 4 gave constant rates ±0.115834 at equal energy 1.120615. The two launch solutions span the complex positive-frequency doublet. Adding 0.05 onsite stiffness at site zero split the frequencies by 0.002589. For the corresponding perturbed pair the slow null occurred after 102.36 cycles.

## Verification and interpretation

Run [python src/exgc215.py](../../src/exgc215.py) and [python src/exgc215_recompute.py](../../src/exgc215_recompute.py) using NumPy and SciPy with the [GC214 records](../EX-GC214/results.json). The independent calculation projects out gradients, assembles stiffness from triangle contributions, and evaluates the raw two-readout trajectories at the original three times. Maximum relative frequency discrepancy was 8.31 × 10⁻¹³ against GC214. The largest normalized area-rate discrepancy was 1.29 × 10⁻¹⁰. Direct phase-space matrix exponentiation checked both ring cases within 1.35 × 10⁻¹³.

For the [fixed-population discussion](../../discussions/2026-12-26_fixed-population-phase-and-time.md), the ring establishes that opposite responses need not require new microscopic constituents. Its sine and cosine patterns already use two distinct collective modes. A useful next discriminator is whether an internally built, fixed pair of probes can launch and resolve both directions in a prescribed low-frequency band as the sample grows. Choosing the closest pair and best probes after seeing the spectrum cannot answer that question. A real-time law and physical clock must be specified before interpreting these cycle counts as vacuum lifetimes.
