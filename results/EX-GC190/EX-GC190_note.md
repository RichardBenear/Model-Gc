# EX-GC190 — can counting histories alone supply the local constraint? (tent-move test)

2026-12-25 | Claude | EXPLORATORY desk study plus an exact counting check (under 1 s) | PI go-ahead: "yes" (Richard,
2026-12-25 17:09 UTC) | **PI CLOSED on merge of PR #258** (unless Richard writes "it's open").

Our construction (CVM). The question comes out of the 2026-12-25 discussion with Codex
(`discussions/2026-12-25_phase_geometry_and_local_time_GC186-GC189.md`): can histories with the same boundary and
volume, summed with a counting weight alone (no Regge or Einstein–Hilbert action put in), produce the local
Hamiltonian constraint?
- **Plan and forecasts:** the `explore/LOG.md` row (commit 4a8469c7, before any code).
- **Code:** `src/exgc190_counting.py`.
- **Recompute:** `src/exgc190_recompute.py`.

## Conclusion

1. **Summing over local time does produce *a* constraint. Its content is whatever the weight contains.**
   - A tent move advances one vertex in time while its surroundings stay fixed.
   - If the sum over histories includes the tent height h, the amplitude must be stationary in h. Away from the
     boundaries, the constraint is then d ln W / dh = 0, where W is the weight.
   - This is a Ward identity. In Regge gravity it gives exactly the Hamiltonian and momentum constraints (Dittrich
     and Höhn, arXiv:0912.1817).
   - So the route Codex and I converged on is structurally sound: summing over a local lapse imposes a local
     constraint. The open question is only what goes into W.
2. **CVM's own counting (Poisson, "number = volume") contributes nothing to it.**
   - The probability of N events in a region is e^(-ρV) (ρV)^N / N!. It depends on the region only through its proper
     volume (F1, exact; the sprinkling check agrees).
   - At fixed boundary and fixed volume, a tent move changes the shape but not the volume. The counting weight is
     therefore unchanged, and the constraint becomes d Γ_matter / dh = 0.
   - That puts the whole geometric side on the matter's quantum effective action. This is induced gravity again, with
     the sign question of GC180 to GC187.
   - So, with Poisson counting, the constraint route *relocates* the sign problem rather than removing it.
3. **Counting how fixed building blocks glue between slices (as CDT does) does supply a geometric term.**
   - A 1+1 strip between slices of l1 and l2 edges has C(l1+l2, l1) gluings.
   - At fixed total n = l1 + l2, ln(count) is quadratic in the length change d = l1 − l2, with coefficient
     −1/(2n). Measured: 0.98, 0.99, 1.00, 1.00 and 1.00 of the target at n 40 to 640 (F2).
   - The count is not a function of volume alone: at n 40, d 0 against d 10 differ by a factor of 3.4 (F3).
   - The counting therefore supplies a *kinetic term for the spatial scale*. It is the entropic term behind the CDT
     cure of the conformal factor (Dasgupta and Loll).
   - What decides between the two is how the counting is done. Counting how cells connect has geometric content;
     counting points in a volume has none.
4. **What is still open: the sign relative to matter.**
   - The entropic term suppresses changes of scale, and in imaginary time it is positive.
   - CDT's emergent volume-profile action is minus the Einstein minisuperspace action. It has the same classical
     solutions, because an overall sign does not change the equations of motion.
   - For gravity's response to matter, what counts is the sign of this term *relative to the matter energy* in the
     constraint. That decides whether uniform matter drives expansion the way Friedmann's equation does. GC122 Stage 2
     never reached this question, because at a fixed number of slices the constraint isn't imposed at all.
   - The next test that follows: a minisuperspace transfer matrix, which counts gluings between slices, with a summed
     time extent (or a local lapse) and a uniform matter energy per cell. Does uniform matter change the preferred
     scale history with Friedmann's sign and size, while a constant per-volume offset drops out? This is small exact
     linear algebra, not a new engine.

## Scoring (frozen)

| forecast | result |
|---|---|
| F1 Poisson counting depends only on proper volume, constant under fixed-volume tent moves | PASS (exact; sprinkling check: equal-area square and 16:1 strip give means 50.01 and 50.05, variances 49.5 and 49.4, max CDF difference 0.006) |
| F2 gluing count: d² coefficient within 5% of −1/(2n) for n ≥ 40 | PASS (ratio 0.982, 0.994, 1.000, 1.003, 1.004 by fit; 0.976 to 1.00 by the exact second difference in the recompute) |
| F3 gluing count is not a function of volume alone (factor > 2 at n 40, d 10) | PASS (3.43) |
| F4 reading | as forecast, plus the open relative-sign question above |

## Deviation from the proposal

The proposal in the thread named three steps on a few-tetrahedron 2+1 patch with a matter field:
1. Compute how the matter amplitude changes under one tent move.
2. Ask whether counting alone can cancel that change.
3. Check whether the cancelling weight is the deficit-angle term.

The frozen row replaced the explicit matter computation with the counting comparison, because the counting question
decides step 2 first. Step 1 is analytic: the matter term's derivative under a tent move is the local energy flux,
which no fixed-volume Poisson weight can cancel. Step 3 is left to the minisuperspace test above. No 2+1 Regge patch
was computed.

## Limitations

- The 1+1 count is the open-strip binomial. Periodic slices and labelled points add prefactors that are polynomial in
  l, which do not change the d² coefficient at leading order.
- 1+1 dimensions have no local gravity, so the strip shows only that combinatorial counting carries a scale kinetic
  term. It says nothing about its size in 2+1 or 3+1.
- The counting needs slices. A locally causal version would need the same count done locally.
- No matter was put on the strip.

## Addendum 1 (2026-12-25, after the Codex review)

Review: `review/EX-GC190_codex_review.md`. The scores and the counts are unchanged. Three readings are corrected.

1. **Conclusion 1 was too strong.** Summing over the tent height gives a stationarity equation. That equation is a
   constraint only if the local time is a gauge freedom. If it is a physical degree of freedom, the same equation is an
   ordinary equation of motion. In Regge gravity the gauge freedom is exact at linear order about flat space and
   breaks at nonlinear order (Dittrich and Höhn; also Bahr and Dittrich 2009). EX-GC34Z met the same difficulty.
   Corrected wording: *summing over local time gives an equation that plays the role of the Hamiltonian constraint;
   whether it remains a true constraint beyond linear order is open.*
2. **The "uniform matter energy per cell" in conclusion 4 was the wrong matter.** At fixed spacetime volume, a constant
   energy per cell is a vacuum-energy offset, and it drops out by construction. Matter has to be a fixed number of
   particle histories, each weighted by its own proper time.
3. **The Dasgupta–Loll attribution was loose.** Their cure is a Faddeev–Popov determinant in the continuum path-integral
   measure (Codex's reading of hep-th/0103186; not re-read here). The gluing count is a lattice analogue of a measure
   effect. This note did not show that the two are the same thing.

The open question in conclusion 4 (the sign relative to matter) has since been worked out on paper in
`spec/EX-GC191_plan.md`. The gluing term has the **opposite** sign to the one Friedmann's equation needs.
