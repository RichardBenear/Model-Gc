# EX-GC159-P17 — Can the stationary solution continue beyond weak fields?

2026-12-20 · CVM · EXPLORATORY · ChatGPT / Codex designed, implemented and ran the checks · PI closure open

**Yes, conditional on fixing the average box shape.** On 64 layers the nonlinear solver followed four increasing source levels. All nonuniform force checks passed. The force trying to change the average shape rose from 1.14% to 11.68% of the applied source amplitude. Volume counting alone does not forbid this change. The result supports a constrained family of static solutions. A physical reason for the extra constraint remains missing.

[P16](../P16/README.md) · [Profiles, residuals and failed attempts](results.json) · [Check script](verify17.py) · [Log](../../../archive/explore_LOG_to_2026-12-21.md)

## 1. What was allowed to move

Follow the [GC127 clock-source convention](../../../src/exgc127_score.py) in the [nonlinear GC129 engine](../../../src/exgc129.py). Use design A at full mass scale with the spin connection active and the P16 local normal ordering (LNO) by cell shape. GC127's original weak mode had q = 0.005 and half-scale masses. Our longest period is 64 steps, q = 0.09817, at the GC129 scale. This is a continuation of the same kind of response at an accessible wavelength, not the identical GC127 mode.

For each layer j write the diagonal log metric in normal, two transverse and clock order as

$$
h_j=(B_j,-(A_j+B_j)/2,-(A_j+B_j)/2,A_j).
$$

Exponentiating gives determinant one exactly. The two transverse directions remain equivalent by planar symmetry. No spatial-to-clock ratio was imposed. For $C_j=\cos(2\pi j/n)$ add a source term $J\sum_j C_j A_j$ to the vacuum cost per transverse cell. This is a signed density contrast on a periodic box. It is a controlled external clock source, with no dynamical matter stresses, no binding model and no isolated positive point mass.

As an additional boundary choice, fix the means of A and B to zero. This keeps the background box shape fixed in logarithmic variables. Use the fundamental clock amplitude $a=-2\langle AC\rangle$ as continuation parameter and solve for J. This allows us to detect a source turn instead of forcing J to increase. For an even source the search uses reflection-even harmonics. All nonuniform residuals, including reflection-odd ones, are checked independently of that reduction. At n=64 there are 126 independent mean-free planar variations. The response ratio is $\langle BC\rangle/\langle AC\rangle$. It is not a light-bending measurement.

The residual is the largest component of the two mean-removed gradients of the sourced functional. The registered tolerance is the larger of $10^{-10}$ and $10^{-5}|J|$. This is a numerical force tolerance, not a bound on model error. The source is solved by projection onto C. A small residual does not prove uniqueness, dynamical stability or a microscopic selection principle.

## 2. Continuation results

The 64-layer grid-12 flat linearization gives B/A = 1.03777 approximately (compare the finite-amplitude GC129 reference 1.03407). Its mean-free Hessian has 63 negative and 63 positive eigenvalues. All four nonlinear solutions below were obtained by continuing the previous shape. No turn in the applied source appears at the sampled levels.

| Clock harmonic a | Source J × 10⁶ | Normal / clock | Largest nonuniform residual | Absolute mean normal force / J |
|---:|---:|---:|---:|---:|
| 0.05 | 0.30291 | 1.03375 | 3.75e−11 | 1.14% |
| 0.15 | 0.90321 | 1.02469 | 1.84e−11 | 3.44% |
| 0.30 | 1.77511 | 0.99806 | 2.65e−11 | 6.95% |
| 0.50 | 2.88263 | 0.95511 | 3.29e−11 | 11.68% |

Only the grid-12 continuation was run at this length. The ratio passing through unity does not verify nonlinear GR. Shorter 16- and 24-layer tests reached a=1 but represent different physical wavelengths. The source needed at a=0.5 is about 5% below the value extrapolated linearly from 0.05.

## 3. Can counting alone enforce this equilibrium?

No, for the tested source and boundary conventions. Counting fixes the trace separately in each cell. It allows a uniform displacement of B with a compensating transverse change, even with the entire clock profile fixed. Its derivative per layer is the mean B force. A clock-only cosine cannot supply that missing uniform stress. Restricting the means hides it in the reaction forces at the boundary.

There is a useful weak-field check. The shape subtraction makes the LNO vacuum cost identically zero for **every** constant metric. At flat geometry the Hessian therefore kills uniform variations. Translation symmetry forbids mixing a constant and a nonzero wave number at quadratic order. If a smooth branch through flat space has first-order nonuniform response d, then the mean force begins at second order with the derivative of the wave stiffness under uniform strain. An order-$a^2$ correction to the layer shapes cannot cancel that contribution through the flat Hessian. Even an order-a constant shift has no such effect, because a cubic term with two constant legs and just one nonzero frequency averages to zero. This argument assumes a regular branch and no additional first-order zero modes excited. It does not exclude a different background, additional matter stress or another constraint.

At n=64 on grid 12, evaluating the near-linear trial with B/A = 1.03407 gives mean normal gradients of −8.65e−10 and −3.46e−9 at amplitudes 0.025 and 0.05. Doubling a nearly quadruples the effect. At 0.05 the fully adjusted solution retains −3.46e−9. Grid 16 on the nearby B/A = 1 trial gives −3.17e−9. This last comparison changes both the grid and the seed. It is not a second fully converged continuation. The force changes sign on some shorter boxes. It should not be treated as a universal pressure.

## 4. Stability and competing solutions

The short-period control matters. At n=8 the weak source slope is negative, unlike the longer boxes. With grid 10 the original root search missed tolerance at a=0.75. At grid 14 it missed at 0.5. A perturbed seed on grid 14 recovered the same nearby solutions through 0.3 and reached 0.4, then failed at 0.5. The flat negative eigenvalue count changes from 11 to 9 out of 14 with that grid change. A small mode crosses zero **between discretizations**. This is a resolution warning, not a measured bifurcation.

At n=16, grid 12, the full mean-free static Hessian has 15 negative and 15 positive directions at flat space and again at 0.3 and 1. At the two nonzero checks its smallest absolute eigenvalues are 2.98e−5 and 2.10e−5. The source tangents are positive. Shifting the initial guesses toward a soft direction returned matching source values within 3e−12 at common amplitudes. At grid 16 the endpoint source differs from grid 12 by about 4%. At n=24, grid 12, the endpoint ratio is 0.233 versus 0.062 on 16 layers. Wavelength dependence remains strong. The unsubtracted 8-layer control has negative source slope and a substantial uniform residual already near flat space.

There is no justification for minimizing over all metric components. Hessian inertia concerns a static Euclidean problem. It does not count propagating instabilities. Sparse checkpoints cannot rule out intervening turns, disconnected roots or additional stationary branches.

## 5. Decision and reproducibility

**Next check.** Replace the imposed contrast with a complete matter system. Compute its response to both uniform strains, including the stresses that maintain a stationary distribution. Ask whether the two missing forces cancel at second order without subtracting them by hand. Compare to fixed boundaries, where an external reaction is allowed. If positive rest energy introduces a uniform clock source at first order, account for the background before assuming a flat periodic solution. No Einstein equation, entropy extremum or fitted G entered P17.

The engine uses P16's [source dependencies](../P16/inputs.json). Transverse Fourier phases are absorbed into the cochain basis. The geometric matrix factors are differentiated with centred steps of 1e−5 and the spectral log by analytic differentiation. On two irregular profiles, agreement with direct GC129 was within 1.24e−12 and the directional derivative differed from a separate energy difference by under 4e−11. The 64-layer version chunks the same derivative to bound memory. An initial projected-gradient call stopped on a variable-name collision, corrected before the long-wave runs. Failed residual checks remain in the records.

Run in this folder with the repository src on PYTHONPATH. Windows 11, Python 3.13.2, NumPy 2.2.4, SciPy 1.16.1, one local worker, single BLAS thread. Successful batch endpoints sum to 413.5 process seconds. Including checks, startup and the interrupted diagnostic, approximately 0.12 local core-hours, below the 2 core-hour cap. No cloud jobs. Local working folder gc159p16 contains the P17 scripts and batch outputs. The published JSON groups stdout records by the names below. CPU is cumulative per process.

~~~text
python -c "from model17 import *;gate(8,8);gate(12,10)"
python branch.py 8 10 0
python branch.py 8 14 0
python -c "from branch import *;run(8,10,True,targets=(.05,.3,.5));run(12,10,targets=(.01,.1,.3))"
python weak.py 12,14 16,12 16,16 24,12 24,16 32,12
python track.py 16 12 0 0 .01,.05,.1,.2,.3,.45,.6,.8,1 > t16.txt
python track.py 16 16 0 0 .01,.05,.1,.2,.3,.45,.6,.8,1
python track.py 24 12 0 0 .01,.1,.3,.6,1
python track.py 8 14 0 0.15 .05,.15,.3,.4,.5
python track.py 16 12 0 0.1 .1,.3,.6,1
python long.py
python hess.py t16
python large.py 64 12 0 0 .05,.15,.3,.5
python verify17.py
~~~

After the gate checks the batches are b810, b814, short, weak, t16, t16b, t24, alt8, alt16, long, hess and actual. The raw comparison is confined to the short box. No previous scores were changed.
