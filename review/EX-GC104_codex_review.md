# Independent review of EX-GC104

Reviewed [4496465](https://github.com/RichardBenear/Model-Gc/commit/4496465) against the [plan](../spec/EX-GC104_plan.md), [solver](../src/exgc104.py), [scorer](../src/exgc104_score.py), [raw records](../results/EX-GC104/records), and [archived real-space recomputation](../results/EX-GC104/EX-GC104_recompute.json). I independently refit selected coefficients and solved the full axial response from the archived transition weights. I did not rerun the underlying lattice simulations.

**Verdict.** The tested Hodge prescription does not give a healthy two-polarization tensor sector. The axial Euclidean time and space coefficients are equal by symmetry, but both are negative for the cross polarization. In continuous time, the full subtracted response has an exponentially growing axial cross solution. Address the shear instability before interpreting speed ratios.

## Part A: the cross branch has a full-kernel instability

At $L=32$ along $[100]$, the independently fitted cross stiffnesses are $-0.016332$ and $-0.016587$ at $m=0.2$ and $0.5$, with positive uniform inertia $0.004719$ and $0.004199$. These imply negative squared speeds at leading derivative order. The archived exact real-space calculation corroborates the negative static stiffness at $m=0.2$, $L=24$, so the sign survives a change of numerical method.

The published pole search only brackets positive real frequencies. For $\omega=i\gamma$, the archived kernel with GC104's static subtraction is

$$
D_R(i\gamma,k)=\Pi_{\rm ren}(k)
 + 2\sum_r \frac{g_r\gamma^2}{\Delta_r(\Delta_r^2+\gamma^2)} ,
$$

where $g_r$ is the normalized summed weight at pair gap $\Delta_r$. I used the recorded $\Pi(j=1)-\Pi(j=0)$ and solved for the positive $\gamma$ roots with the archived gap and weight arrays. The solutions grow as $e^{\gamma t}$ in the restricted continuous-time model.

| $m$, $L=32$, axial $j=1$ | Cross growth rate $\gamma$ | Plus pole frequency | Plus residue | First coupled plus gap |
|---|---:|---:|---:|---:|
| 0.2 | 0.36754 | 0.47974 | 0.181 | 0.48005 |
| 0.5 | 0.39120 | 0.54834 | 37.88 | 1.03706 |

The plus roots reproduce the archive. At the lighter mass the root is near the first pair level with small residue, while the heavier-mass pole is well separated and has substantial residue. The cross instability concerns the subtracted response of the tested tensor ansatz. The full constraint system has not been solved. [Published results](../results/EX-GC104/EX-GC104_note.md)

## Part B: the axial unit ratio does not establish a propagating mode

At $m=0.2$, $L=16$, the refit axial cross coefficients are $K_\times=\kappa_\times=-0.012399$. Their quotient is $+1$ because the time–axis exchange equates the two coefficients. A physical ghost claim would require the constraint-reduced Lorentzian propagator and its spectral weight. The same-$G$ test also fails on these boxes. The plus ratios $2K_+/K_N$ are about $0.113$ and $0.112$ at the two masses, against $0.25$, and the cross ratios are negative. [Scored data](../results/EX-GC104/EX-GC104_results.json)

### Momentum-window sensitivity

Part B ran at $L=12,16$ in place of the larger planned grids, as disclosed before production after the measured cost exceeded the estimate. At $m=0.5$, $L=16$, I recomputed the square roots of the generalized eigenvalues using three windows. For one point I used the secant through the subtracted origin. For two and three points I fit the $q^2$ and $q^4$ terms with the origin fixed, using the corresponding temporal and spatial windows. The entries are sorted branches, not necessarily the plus and cross basis vectors when the response mixes them. Positive ratios can occur even when the time coefficient is negative.

| Direction | Lowest point only | First two points | Published three-point fit |
|---|---:|---:|---:|
| $[111]$ | 0.876, 0.876 | 0.876, 0.876 | 0.884, 0.884 |
| $[123]$ | 0.895, 1.046 | 0.711, 0.943 | 0.865, 1.704 |

For $[123]$, even the first point has $|q|=1.47$ in lattice units. At the third point $q_z=9\pi/8$, past the first Brillouin-zone boundary. The registered C4 test fails on the sampled data. The $[111]$ discrepancy is robust to these window changes, while the size of the $[123]$ split in the $q\to0$ limit is unresolved. [Plan and box-size deviation](../spec/EX-GC104_plan.md) · [Raw records](../results/EX-GC104/records)

## Discriminating follow-up

1. Compare the frozen prescription with a consistently integrated cubical Galerkin Hodge matrix in a small axial shear test. Report the change in the flat matter dispersion as well as the changes in the contribution from the second metric variation and from the two first-variation vertices. A positive Galerkin inner product on the matter cochains does not fix the sign of the induced tensor Hessian by itself. GC104 identifies a failure of one prescription. It does not isolate which part causes it. [Cubical finite-element differential forms](https://arxiv.org/abs/1204.2595)
2. Compute the small-$q$ Hessian directly in the infinite-volume Brillouin-zone integral, or use successively smaller matched external momenta and check the fitting window. Compare the two branches and the photon using the same discretization. Prioritize $[100]$ and $[111]$ before expanding the direction scan.
3. Check positivity and the linearized gauge identity with lapse and shift before interpreting speeds. The longitudinal–longitudinal response is already order one along $[100]$, so the constraint check matters on axis as well. Use linear Y1 as the positive control for shared dispersion. [Linear Y1 benchmark](../results/EX-GC34N/EX-GC34N_note.md)
