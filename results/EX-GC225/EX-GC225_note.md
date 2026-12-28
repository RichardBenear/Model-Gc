# EX-GC225 — Microscopic instability under phase and amplitude excitation

2026-12-27 · Codex · EXPLORATORY · [Plan frozen at bb1ef93](../../spec/EX-GC225_plan.md) · [Scores](scores.json)

## What counts as equal energy?

The catalog through GC224 (406 entries) includes GC34F and GC35C on growing errors and drift, GC104–106 on shear instability, GC215–221 on phase, boundaries and energy transfer, and GC222–224 on information and microscopic sensitivity. I found no earlier test of the GC224 onset across matched phase and density starts.

Each of eight periodic 4D Voronoi graphs per size has fixed topology and centered random site offsets ε. L is the unweighted graph Laplacian divided by mean degree. The dynamics are i dz/dt = Lz + (ε + 8ρ)z, where ρ = |z|²−1. For each graph, use one centered unit RMS cosine w of wavelength four (axis-aligned at 256 sites, rotated at 1,024), cycling through four directions. Launch from:

    P: z = exp(i a w)      D: z = sqrt(1 + d w)
    H/N = [z* L z + εᵀρ + 4 ρᵀρ]/N

P changes phase while keeping magnitude one. D changes magnitude while all phases agree. d is the RMS variation of density, not amplitude. Solve numerically for the nonnegative d matching the full P energy relative to the uniform state on each graph. Both launches have unit mean squared magnitude. The horizontal scale a labels the energy of the phase launch. For D it is only an equivalent label. Zero is the identical uniform start for both. Static offsets still drive it. Pairing controls the initial energy, graph, site offsets and spatial template, not every modal population.

## Measurement

Advance each launch and a copy perturbed by a common random RMS phase of 1e−7. Every unit, align the copies' common phase, measure complex RMS separation, add its base-two log relative to 1e−7 to a running total, restore the small separation and normalize. Fit the slope in each time window (inclusive). A rate .05 means one doubling in 20 model units. The group onset requires growth above .05 in at least seven of eight graphs and at every higher tested level. It is a detection rule. No theoretical significance is attached to .05.

Also track global unit-phasor order, mean edge cosine and GC221's positive graph energy share above the .50 cycle frequency boundary, using q(q+16) ≥ π² for eigenvalue q. The partition includes the static shift mean(ε²)/16. The late share minus the initial share measures a net change, not cumulative flux. Phase coherence starts at unity for D even in a high-energy case.

At times 20 and 40 reverse both an exact copy and a 12-bit phase record with exact site amplitudes, restoring the link energy of the rounded phases by common rescaling as in GC223. Evolve for the same time. Score the signed launch projection within 10% for P (sine in mean phase frame) or D (density offset). This single precision probe is a proxy for sensitivity, not a full bit threshold. D's amplitude pattern is retained at reversal and the measured quantities differ, so the echo comparison is secondary.

## Result

**Both ways of launching a wave crossed the chosen instability criterion at the same tested energy level within each size and window. That level changed with size and observation time.** The experiment establishes a crossover in finite-time sensitivity. It does not locate a universal critical point.

![Median growth rates and number of graphs above the cutoff](onset.png)

Top: medians over eight graphs, with middle 50% shaded. Bottom: counts at three times, dashed horizontal guide at seven. The horizontal axis labels both starts by equivalent phase spread. In the table P/D denotes phase/amplitude.

|Sites|5–30 P/D|30–60 P/D|60–120 P/D|Late median energy per site, preceding → passing level|Density RMS d at passing level|
|---:|---:|---:|---:|---:|---:|
|256|.40 / .40|.35 / .35|.35 / .35|.0446 → .0601|.1201|
|1024|.35 / .35|.30 / .30|.25 / .25|.0203 → .0315|.0879|

At 1,024 sites and .20, three phase and five amplitude launches exceeded .05 in the late window. At .25 all eight of each did. Energies at .25 ranged from .03062 to .03241 per site. At 256 sites and .30 the counts were five and six. At .35 all passed, spanning .05848–.06179. These are intervals between measured levels, not confidence intervals. The test changes both box size and direction family. Finite size, direction and individual realization cannot be cleanly separated here.

Changing the late rate cutoff from .05 to .02 moved onset to .30 and .20 for 256 and 1,024 respectively. Raising it to .10 gave .35 and .30. Both launches agreed in these comparisons. Requiring six graphs instead of seven moved the small amplitude case to .30 while its phase counterpart stayed at .35. Requiring all eight kept the primary onsets. Matching to one grid interval is weaker than proving identical dynamics.

### Longer observation

After seeing the 1,024-site time dependence, I repeated the 256-site sweep through .40 for 240 time units. [Extension data](extended.json) give .35 for both starts in 120–180, 180–240 and the pooled 120–240 interval, requiring persistence through .40 only. The median rates at .35 in 120–240 fell to .123 and .120 from .170 and .223 in 60–120. A stable crossing in this slice is compatible with changing individual rates. The larger networks were not extended.

### Coherence, energy and reconstruction

Medians at 1,024 sites during 60–120. Energy changes are percentage points of the shifted positive budget. Each column is computed separately from paired runs.

|Equivalent a|Rate P/D|Global phase P/D|Edge cosine P/D|Gain in faster modes P/D|
|---:|---:|---:|---:|---:|
|.06|≈0 / ≈0|.998 / .998|.997 / .997|.25 / .23|
|.20|.043 / .060|.989 / .988|.987 / .987|6.5 / 8.4|
|.25|.116 / .099|.984 / .983|.982 / .981|12.4 / 16.6|
|.35|.203 / .312|.972 / .971|.966 / .966|23.1 / 34.0|
|.40|.286 / .424|.965 / .963|.957 / .956|29.1 / 39.2|
|.60|.585 / .619|.933 / .930|.908 / .907|42.4 / 58.8|
|.80|.634 / .711|.894 / .893|.845 / .845|46.3 / 67.6|

Microscopic errors can grow with very little loss of visible phase alignment. A larger increase of faster-mode share for D partly reflects a lower starting share. At .60 it started near 18% versus 35% for P, ending near 76% versus 77%. Equal energy does not fix which modes are excited or their subsequent growth rates.

At 1,024 sites the 12-bit echoes at .25 succeeded on all eight graphs for both launches even at 40. At .40 all passed at 20 but only two phase and zero amplitude launches passed at 40. Thus the sensitivity criterion detects growth before a particular finite-resolution recovery procedure necessarily fails. The echoes do not determine a universal bit cost.

## Verification and reproduction

All unrounded echoes passed the 10% projection check. Maximum pair energy mismatch was below 4.2e−15 per site, rounding correction mismatch below 1.3e−15, maximum sampled drift below .00075 and norm error below 3.4e−15. At half step the late single-graph threshold on seed zero changed from .35 to .30 for the 256-site amplitude start. The other three size and launch cases were unchanged. Neither matched rates nor full trajectory convergence are assumed. Median absolute rate shifts on these graphs were .0062 and .0195. No planned numerical flag fired.

Run from the repository with the GC220 graph code, NumPy, SciPy and Matplotlib:

    python src/exgc225.py
    python src/exgc225_scores.py
    python src/exgc225_plot.py
    python src/exgc225.py --extend
    python src/exgc225_extended.py

Each NPZ stores phase then density cases in level order, full energies H and matched d, cumulative growth and trace at integer times (global phase, edge agreement, fast share). Primary archives include echo ratios (exact, rounded; zero omitted) and match errors. In scores, onset indices are zero-based into levels. The alternate order is lower cutoff, higher cutoff, six graphs, eight graphs. The half-step pair is primary then refined, phase then density. Runs use symmetric splitting with linear half hops around each unit and eighth-degree Taylor propagation, dt=.04 or .02. GC224 used a different half-hop sampling schedule and a shorter horizon. Rates need not match digit for digit.

A next test should hold wave direction as well as wavelength fixed, extend the larger graphs, and sample more densely around .20–.35 before attributing the trend to a large-system transition. These are classical model time and energy units.
