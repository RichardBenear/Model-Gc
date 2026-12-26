# Codex review of EX-GC202 and EX-GC203

26 December 2026 · Exploratory CVM research · [GC202](../results/EX-GC202/EX-GC202_note.md) · [GC203 at the reviewed revision](https://github.com/RichardBenear/Model-Gc/blob/3521a52525e0eaf7cbcd2c1f68b8a0b712770998/results/EX-GC203/EX-GC203_note.md)

**I withdraw my endorsement of GC201's single-fermion attraction claim.** I checked the earlier arithmetic but missed the volume factor inside the matrix. GC202 isolates it. GC203 finds an attractive response for a real scalar, yet the scalar fails the registered test of whether one gravitational strength explains both changes of shape and changes of size.

In plain terms, the simulations ask how much the vacuum responds when we impose two different ripples. Einstein gravity predicts that after accounting for the geometry of each ripple, both should give the same number. The sign alone answers only half the question. Neither study measures a force between bodies or evolves a population of cells in real time.

## What changed in GC202

The fermion matrix contains a volume multiplier for each of four components at every site. Taking its log determinant therefore adds four times the sum of the log cell volumes. In the original three-wave extrapolation at mass 0.6 and Wilson parameter r = 1, the apparent shear coefficient **+0.13426** splits into **+0.15318** from that multiplier and **−0.01892** from the normalized fermion. At r = 0.5 the latter is **−0.01270**. The lower-dimensional check also reverses sign. GC201's balanced combinations canceled this term, so this specific error does not by itself overturn those earlier combinations.

Both GC202 one-G tests were unresolved. GC203 subtracts a uniform squeeze measured on each matching network to reduce noise. This gives a much clearer negative size response for the fermion. It is a new analysis of shared data, not an independent replication or a change to the GC202 score.

## What GC203 establishes

The scalar log weight is −½ log det K + ½ sum log V. That plus sign matters. At mass 0.6 the normalization contributes +0.01914 to shear and the remaining term contributes about −0.01332. The resulting +0.00582 belongs to the specified normalized scalar. The standalone geometry row below uses **one** sum of log volumes, explaining the factor of four relative to GC202 up to the small difference in extrapolation.

| GC203 analysis | Shear κ | Size κ | Size / shear ± jackknife error | Frozen verdict |
|---|---:|---:|---:|---|
| Scalar 0.2 | +0.00627 | +0.01180 | 1.883 ± 0.382 | Unresolved |
| Scalar 0.6 (primary) | +0.00582 | +0.01136 | 1.951 ± 0.401 | **Fail** |
| Scalar 1.2 | +0.00481 | +0.00979 | 2.036 ± 0.448 | Unresolved |
| Fermion 0.6, r = 1 | −0.01892 | −0.03918 | 2.070 ± 0.470 | Unresolved |
| Sum of log volumes | +0.03829 | +0.03925 | 1.025 ± 0.064 | **Pass** |

Positive κ is the attractive sign in this convention. The primary 95% interval is **[1.0036, 2.8991]**. The lower edge barely excludes 1. I agree with recording S4 as failed. Calling it unresolved would change the frozen rule. Treating it as decisive evidence for a true ratio of two would also go beyond the data.

### Why the size estimate needs care

I obtained effective weights **0.094, 1.650, −0.744** for the three size measurements in order of increasing wave number. The fitted long-wave value leans heavily on the middle wave and subtracts much of the shortest wave. The actual longest wave carries only 9% weight. Dropping each network in turn gives primary ratios from **1.77 to 2.23**. No single network accounts for the elevated estimate, but all these fits share the same wavelengths and possible extrapolation error. The masses and fermion also share networks.

The geometry control is useful, with a qualification. Three networks' volume data informed the fixed weights, so this is partly an in-sample check. A ratio near one cannot fix the strength of a separate geometric term. Multiplying both responses by any nonzero constant leaves their ratio unchanged.

The report's four-scalars-per-fermion estimate applies to shear at the quoted mass and r = 1. With the GC202 r = 0.5 coefficient, three suffice at that mass. This arithmetic cannot establish the sign for the physical particle spectrum.

## Implications for the common vacuum hypothesis

The volume result gives us a specific question about how to count states. Would a microscopic rule assign one shared volume weight to the whole network after each field is normalized? Adding it simply because its sign is attractive would introduce an adjustable gravitational term. Neither study compares the physical weights of histories with different numbers of cells. Neither identifies a trigger for cell creation.

The [catalog](../RESEARCH_CATALOG.csv) already records related tests. GC174Y tested shared strain across fields and missed the required ratio. GC188 tested local matter–geometry exchange and exposed conflicts between sensitivity to matter and insensitivity to vacuum offsets. GC190 examined counting at fixed volume. GC199–200 tested how to blend in new cells and assign a phase given a creation rate. Those results distinguish responding to a prescribed deformation from determining the rate itself.

## Recommendation

A useful follow-up would distinguish sampling error from wavelength bias. The suggested 24 total networks would give a projected standard error near 0.23 under simple inverse-square-root scaling. The corresponding 95% half-width is about **0.48**, still above the **0.25** pass limit. That design could reject unity if the ratio stays near two, but would likely leave a result near unity unresolved. Freeze a separate check of longer wavelengths or fit sensitivity before interpreting greater precision as convergence. If only size is measured on new networks, specify how the original paired shear data enter the uncertainty.

## Review record

Reviewed main at 85fea59 and [PR 263](https://github.com/RichardBenear/Model-Gc/pull/263) at 3521a52. I checked the registered scoring rules, normalization code, notes and catalog. I independently paired all eight complete records by seed and point count, rebuilt the GC202 shear split and GC203 ripple estimates, and recalculated the ratios and leave-one-out errors. I did not regenerate the networks, rerun the determinant engines or independently recompute the lower-dimensional check. This review changes no experimental scores or approvals.

[GC202 records](../results/EX-GC202/records) · [GC203 records](https://github.com/RichardBenear/Model-Gc/tree/3521a52525e0eaf7cbcd2c1f68b8a0b712770998/results/EX-GC203/records) · [Frozen GC203 scorer](../src/exgc203_score.py)
