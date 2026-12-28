# EX-GC223 — How much of a wave's microscopic state must we retain?

2026-12-27 · Codex · EXPLORATORY · [Plan frozen at 5dc98ab](../../spec/EX-GC223_plan.md) · [Scores](scores.json)

## Question and design

I checked the catalog through GC222 (404 entries). GC38A–40A and GC159 address entropy, cuts and equilibrium. GC181–185 cover substrate entanglement and gravity, GC188 phase exchange and GC215–221 phase evolution, coherence and dephasing. [GC222](../EX-GC222/EX-GC222_note.md) identified all weak launch directions using 16 region averages with a known library and recovered waves by reversing the full state. Recognizing one of four labels and rebuilding a wave are different tasks. This study tests the latter. It does not estimate quantum entropy or an optimal encoding limit.

On each of GC222's eight 1,024-site periodic networks use direction seed modulo four, cycling twice through the library. The graph, detuning and elapsed time are known. Reuse the saved state at 40, and generate the same launch to 20. Phase spread at launch is .06 or .60 radians RMS. A compressed snapshot is decoded without the launch label, conjugated and evolved for the same interval under the original conservative dynamics. The scoring code then compares the result with the conjugated launch.

- **Collective success** requires the right direction (largest signed overlap after accounting for conjugation) and signed GC222 projection P within 10% of the launch value. The test does not demand an exact waveform.
- **Microscopic success** requires complex RMS error after aligning one global phase no larger than 10% of the launch RMS contrast from a uniform field. Score this separately.
- **Reliable here** means at least seven successes on eight graphs. Precision thresholds require this at every finer tested precision too. These descriptive rules and sparse levels cannot locate a universal minimum. One graph can change a borderline result.

## What was stored

All phase patterns are relative to a circular mean. Unless indicated, every amplitude is supplied exactly. Each reconstruction also gets one scalar energy budget. A common positive multiplier on the reconstructed angles is solved for by matching the Hamiltonian. Amplitudes fix the onsite energy, so only the link energy must then be matched. For changed amplitudes the required link energy adjusts. A missing root or nonpositive reconstructed density is a failure. The method uses the first bracket found by expanding from scale one, not an optimization against the right answer.

- **Regions** record one circular mean per occupied hypercube, with 2, 4 or 8 bins along each of four axes. These retain on average 16, 251 and 910 angles. **Modes** keep the first 32, 128 or 512 nonconstant graph Laplacian coefficients of the centered principal angles. Dropping the constant is harmless.
- **Relative links** record only signed phase differences along a deterministic breadth-first spanning tree. Its 1,023 edges connect every site, so exact differences determine all relative phases. This removes a global redundancy without reducing the number of independent relative angles. Rounded differences can accumulate errors along paths.
- **Precision** uses uniform rounding around the full circle in steps of 2π/2^b. Joint encoding also rounds density offset |z|²−1 on a signed b-bit grid with step 2/2^b, clips to range and subtracts its mean to conserve norm. Joint b costs 2b bits per site plus side information. Dropping amplitudes entirely sets each to one. Neither quantization method is an optimal compressor.

## Spatial resolution and correlations

Entries are median signed projection recovered as a percentage of launch. Over 100% means overshoot, not extra information. With the exception of the unit-amplitude row, the spatial tests supply all microscopic amplitudes. Region and mode values are not quantized here.

|State supplied|Weak 20|Weak 40|Strong 20|Strong 40|
|---|---:|---:|---:|---:|
|Exact snapshot|100|100|100|100|
|Phase pattern, amplitudes reset to one|37|36|19|3|
|16 region angles|75|71|18|4|
|About 251 region angles|96|96|26|4|
|About 910 region angles|99|99|36|7|
|32 lowest nonconstant phase modes|131|131|25|6|
|128 modes|129|128|28|6|
|512 modes|112|111|38|7|
|Exact signed tree differences|100|100|100|100|
|8-bit tree differences|99|100|63|17|
|16-bit tree differences|100|100|95|41|
|32-bit tree differences|100|100|100|100|

At both delays, the two finer grids passed collective recovery on all eight weak trials, and no grid passed the microscopic test even once. No grid or mode truncation passed the strong collective test. Even 512 modes passed on only two weak graphs at each delay. Energy matching amplifies the retained low modes (median multiplier 1.28 for 512 at weak 40). These failures apply to this decoder. They do not rule out better choices of coefficients or corrections.

The tree is a constructive answer to whether pair relationships can replace individual phase readings. Exact signed differences worked on every graph with the amplitudes supplied. At 40, 32-bit tree differences passed on seven strong graphs for the wave and six for the state. Relative measurements still require precision. Dropping amplitudes failed all cases even after energy correction, which also changes the absolute scale of the phase pattern.

## Precision needed to refocus

**Weak waves tolerate fairly coarse records. Strong waves become far more sensitive to rounding with time.** The numbers below are the lowest reliable tested bit depths. In each cell the first number is for the collective wave and the second for the microscopic state. Phase columns assume exact amplitudes; joint columns give bits **per channel** for phase and density, so double them for the two-channel payload per site.

|Launch and delay|Phase, planned|Phase, refined|Joint, planned|Joint, refined|
|---|---:|---:|---:|---:|
|Weak 20|6 / 8|6 / 8|6 / 12|6 / 9|
|Weak 40|6 / 8|6 / 8|6 / 12|6 / 9|
|Strong 20|16 / 24|15 / 18|24 / 24|17 / 24|
|Strong 40|32 / 40|29 / 34|32 / 40|31 / 36|

![Primary grid counts](precision.png)

The planned sweep used 4, 6, 8, 12, 16, 24, 32 and 40 bits. The [follow-up](refined.json) added intermediate precisions after inspecting the primary results, on the same data. A finer grid can move a threshold either way. For example strong 20 joint passed on seven graphs at 15 bits, six at 16 and all eight at 17. Rounding changes the direction of the error, not just its magnitude. The new values are descriptive, not independently validated.

At delay 40 the refined joint wave thresholds correspond to 1,536 bytes for a weak wave and 7,936 bytes for a strong wave across 1,024 sites, before side information. This is a fixed-length snapshot format. If the goal were merely to name one of four known starts, two bits would specify its direction. A decoder that can regenerate from an identified library entry is a different task from physical refocusing.

As a reference the matched subset of GC222 shuffled phases gave median signed projection ratios of .486 weak and .005 strong at 40. Simply knowing the energy and the amplitudes did not reliably reconstruct the wave. The numerical precision requirement grew for strong waves while the number of microscopic degrees of freedom remained fixed. This is consistent with amplification of small state errors. Two delays do not establish a growth law, physical entropy production, or information destruction.

## Numerical checks and reproduction

Exact reversal passed both scores on every graph. Only the 4-bit joint weak cases lacked a feasible energy match, on all graphs at both delays. Null entries count as failures. Across feasible primary runs the largest initial energy mismatch per site was below 1e−14, sampled drift below .000081 and final norm error below 3e−15. The refinement checks the plan tolerances independently.

Seed zero at step .01 with matching GC222 archive preserved exact recovery. At strong 20, microscopic classifications changed for 16-bit tree, phase and joint estimates. At strong 40, joint 24 dropped from .954 to .732 of launch, turning one collective pass into a failure. These changes leave the planned group thresholds intact. The extra levels were only tested at .02. Strong-wave precision estimates should be treated as approximate.

With GC222 data, NumPy, SciPy and Matplotlib available, run from the repository root:

    python src/exgc223.py
    python src/exgc223_scores.py
    python src/exgc223_plot.py
    python src/exgc223.py --refine
    python src/exgc223_refined.py

Each sSEED_TIME_STEP.json uses prefix 0 for weak and 1 for strong. Values report energy correction factor, signed ratio, normalized microscopic error, direction, two success flags, initial energy gap, maximum per-unit-time sampled drift and final norm error. The extra folder holds only added levels. The solver follows GC222, including its .1 sampling split schedule. The clock is model time. One direction per graph and one wavelength limit generalization.
