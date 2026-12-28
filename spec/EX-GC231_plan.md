# EX-GC231 plan (EXPLORATORY, not run): fix the Wilson strength r by a physical criterion, then read off G with no free knob

Model Gc / CVM work is our own construction. 2026-12-28 | Claude | Requested: "yes, go ahead with 1" (Richard, 19:37 UTC), meaning a plan with a frozen forecast. **No compute is approved yet; this needs a go-ahead and a cap.**

## The question
After EX-GC227–230, one corrected Wilson fermion attracts and gives one G, but κ depends on r: +0.107 at r = 1 and +0.083 at r = 0.5. Option 1 treats the doublers as real heavy species of the substrate. It fixes r from a second, independent requirement, so that κ becomes a prediction.

## Which second observable? (desk assessment; the main point of this note)
| candidate | does it fix r? | verdict |
|---|---|---|
| the light fermion's mass | No. Wilson breaks chiral symmetry, so the light mass gets an r-dependent shift. Requiring it to be light fixes the bare mass *given* r, not r itself. | rejected |
| the doubler masses (about 2r·n/a) | They sit at the cutoff and are not observed, so there is no measured value to match. | rejected |
| the light fermion's dispersion (Lorentz violation at order (ap)²) | It depends on r, but nature gives only an upper bound, so it cannot pick a value. | bound only |
| the vacuum energy (induced Λ) | It depends on r, but this is the cosmological-constant problem: matching it is fine-tuning. | rejected |
| **real-time consistency: a positive transfer matrix with no negative-norm (ghost) branch** | **Yes, a principled selection.** On the hypercubic lattice, Osterwalder–Schrader positivity of the Wilson action holds for 0 < r ≤ 1 (Menotti–Pelissetto 1987, Commun. Math. Phys. 113, 369; the exact range is to be checked in Stage 0). Lüscher (1977) gives the positive transfer matrix at r = 1. Only at r = 1 does the time-doubler branch, with energy ln((1+r)/(1−r)), move to infinity, leaving one branch per momentum. | **chosen** |

So the substrate requirement is that the fermion on the network has a probabilistic real-time reading: a positive transfer matrix with no ghost branch. The project already imposed the same requirement on the scalar in GC197 (gate B). It is a property of the network rule, not a fit to any measured number.

**Caveat, stated up front.** Even with r fixed, κ is a number in *cell units*. Comparing it with Newton's G needs the cell size, which nothing here fixes. What option 1 can deliver:
- r stops being a free knob;
- the fermion's weight relative to the scalar and the photon becomes a prediction (the goal that one substrate fixes all the weights);
- the sign is settled at the selected r.

## Stages
- **Stage 0 (desk, about 0 core-h).**
  - Confirm the positivity range and the r = 1 transfer-matrix result from the two papers.
  - Write the random-network analogue of the test. Take time-direction correlators of a fermion bilinear, projected to zero transverse momentum, and decompose them into exponentials. A ghost branch shows up as a component with negative or oscillating weight.
- **Stage A (hypercubic control, about 0.1 core-h).** Reproduce the known result with the same code:
  - ghost weight above zero for r < 1, vanishing at r = 1;
  - positivity violated for r > 1.
- **Stage B (random network, about 1 core-h).**
  - Run the same diagnostic on flat 4D Poisson networks (exgc202/229 engine) at r = 0.5, 0.75, 1, 1.25 and 1.5.
  - A random network has no time slices, so "time" is a long box axis, and correlators are binned by distance along it, as in GC197.
- **Stage C (only if Stage B selects an r\*, about 1 core-h).**
  - Measure the corrected fermion's shear κ at r\*, with holonomy curvature, Lz 16 and 4 networks.
  - Report κ_fermion/κ_scalar at r\*.

## Forecasts (to be frozen in the LOG row before Stage A; not yet frozen)
- **F1 (control).** On the hypercubic lattice the ghost weight vanishes only at r = 1, to 1e-6. Positivity fails at r = 1.25 and at r = 1.5.
- **F2 (main, uncertain).** On the random network one r\* is selected, in [0.8, 1.2].
  - I consider the opposite outcome plausible, at about 40%: no sharp selection, because irregular links mix the branches.
  - That would be a construction result. Option 1 would then fall back to option 2, a doubler-free fermion.
- **F3 (only if F2 holds).** κ(r\*) lies within 10% of κ(1) = +0.107, and κ_fermion/κ_scalar at r\* lies between 15 and 22.

## Budget
About 2 core-h for Stages A–C on the cloud. Stage C runs only if F2 holds.
