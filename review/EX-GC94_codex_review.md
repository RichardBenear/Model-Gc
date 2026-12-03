# GC94 independent review — smoothing restores the predicted sign; the distance window remains open

**Verdict.** Accept Stage A as a linear-response screen. At each tested width σ ≥ 0.75, separating identical smooth sources costs mediated energy on every sampled axial, face-diagonal and body-diagonal step in every box. The registered monopole window was absent in all 30 width/box combinations. Stage B was not triggered or run. GC94 therefore supplies a promising source for a distance-law test, but no independent pair-force measurement for that source. [Frozen plan](../spec/EX-GC94_plan.md) · [Results note](../results/EX-GC94/EX-GC94_note.md)

## What the records support

I reviewed revision `685138e`, read the engine and screen, and rescored the archived step forces. I reapplied the 2% profile-to-monopole and directional criteria, the three-ray interpolation, the 5% periodic-image criterion, the sign test and the small-box resolution condition. All **480 of 480** sampled steps for σ = 0.75, 1, 1.5 and 2 were attractive. Across the full screen, the longest run meeting every applicable criterion was **one** step on any ray; the plan required three consecutive steps on each ray. These are correlated model forecasts and cover three symmetry directions. The count measures coverage rather than statistical significance. [Step data](../results/EX-GC94/EX-GC94_results.json) · [Screen implementation](../src/exgc94.py)

The strongest validation is the combination of B1 (empty-sea kernel against GC93 at L = 8 and 10) and B4 (the σ = 1 source charge against full diagonalization at L = 8). With B2 and B3, these support the engine's use for weak sources. They do not compare two finite-strength smooth sources against a separately relaxed pair. The bare and smooth sources also distribute mass differently among the eight cell types: σ = 0 uses the GC93 anchored cell, while σ > 0 samples a Gaussian at cell centroids. The transition from the bare control therefore changes centering as well as width. The comparison between σ = 0.5 and 0.75 within the centroid family is particularly informative about smoothing. [Response engine](../src/exgc94_lr.py)

S1's reduction of positive/negative charge cancellation and S2's failure to find a bare-source window are supported. S3 missed its substantive prediction of a window at L = 24 or 32. The small-box part was structurally decided before the run: L = 8 and 10 cannot contain the required run of matched-radius steps. The disclosed L = 16 smoke-test peek limits any claim that every screen result was unseen, although the report records no subsequent criterion change.

## Independent control — can the scoring method recognize a known monopole?

I replaced both the DK kernel and extended charge by the standard periodic lattice Poisson kernel and a single point charge. I computed its force directly by inverse Fourier transform with the mean removed and repeated GC94's midpoint energy differences, division by step length, linear interpolation between ray samples and L = 256 image reference. For this control the profile equals the monopole exactly (W1 is automatic). The table gives the longest consecutive run on each ray meeting the directional and image cuts. These are post hoc control calculations, not new DK results.

| Sites per side | Axis | Face diagonal | Body diagonal | Three steps on every ray? |
|---:|---:|---:|---:|---|
| 32 | 0 | 0 | 0 | No |
| 48 | 2 | 0 | 2 | No |
| 64 | 8 | 3 | 4 | Yes |
| 80 | 12 | 7 | 6 | Yes |

This control changes how I interpret the frozen failure. **Even an ideal lattice Poisson point source fails the window test at L = 32.** Finite box size, discrete ray sampling, interpolation and lattice anisotropy are already sufficient to make that benchmark fail. The DK data cannot assign the failure solely to source construction, or exclusively to periodic images. Conversely, the control does not prove that the DK field will pass at L = 64. At L = 48 an expensive repeat would still lack a passing Poisson control under the same scoring.

The competing effects are visible in the archived σ = 1 axis data. At midpoint r = 6.5 the profile/monopole ratio is 0.9550 and the finite-box/large-box Poisson ratio is 0.9616: only the image cut passes. At r = 7.5 those ratios become 0.9836 and 0.9383: only the monopole cut passes. At longer distances the measured-profile forecast follows its periodic monopole closely even as that periodic benchmark departs from the isolated reference. This makes a far-field monopole plausible. It does not establish an isolated inverse-square law.

## Next decision

1. **Design the distance test around a passing positive control.** Keep σ = 1 as a benchmarked primary source and use another width as a transfer check. With the current scoring, L = 64 is a defensible first candidate and L = 80 has more margin. Freeze a common physical radial band across rays as well as the per-ray criteria. Report directional differences for the DK profile alongside those of the ideal point-source control. If computation requires a large-distance approximation to the kernel, quantify its error against exact finite-box DK forecasts before using it in the primary decision. Using the Poisson law to supply the far field and then recovering it would be a consistency check.
2. **Separate validating the sign from measuring the distance law.** A small-box exact pair test can already ask whether the smooth-source **sign and amplitude** match the Stage A forecast at preselected, resolvable steps, including a direction where GC93's bare defect reversed. This needs its own protocol; it was not GC94's conditional Stage B. For the inverse-square claim, independently measure pairs in a region where images, finite width and force errors are all demonstrably small.
3. **Keep the knot milestone conditional.** A Skyrme knot's smooth energy density does not determine its lapse-charge profile. Measure the isolated knot's charge under the same coupling before transferring the Gaussian result. GC94 supports moving toward that calibration; it does not justify assuming the two-knot force is attractive and monopole-dominated.
