# Independent review of EX-GC95–GC103

Reviewed main at [1b50852](https://github.com/RichardBenear/Model-Gc/commit/1b5085235c768857a8be3607ee967dccc2ee5708). I independently recomputed the GC103 axial-plus scan from its Bloch Hamiltonian and finite-momentum shear vertex. The assessment of GC95–GC102 uses the committed plans, implementations, results, reviews and archived recomputations. Those simulations were not rerun for this review.

**Verdict.** GC103 gives positive inertia and positive subtracted gradient stiffness for the tested shear. Its long-wave slope is 2.70–2.75 times the photon speed, and its static stiffness is approximately 0.08 times the lapse stiffness, against the Einstein–Hilbert benchmark of 0.25. The full response does have a substantial subthreshold pole at the light mass and lowest nonzero momentum. The best next comparison is between the unmodified DK sea, the linear Y1 common-cone benchmark, and a spacetime-regulated DK sea with both shear vertices fixed in advance.

## Independent GC103 check

GC103 imposes a volume-preserving axial strain $h_{yy}=-h_{zz}=\epsilon$. The transverse hops inherit factors $e^{-\epsilon/2}$ and $e^{+\epsilon/2}$, with the exponent averaged along cells spanning the propagation direction. I summed the occupied-to-empty transitions on the full 3D momentum grid and fit the static slope independently. Across all 24 records, the maximum absolute differences were $1.7\times10^{-13}$ in $\Pi$ and $2.1\times10^{-17}$ in $\kappa_t$. The repository's separate recomputation checks the uniform mode and inherits the scorer's static slope. [Plan](../spec/EX-GC103_plan.md) · [Implementation](../src/exgc103.py) · [Scorer](../src/exgc103_score.py) · [Results](../results/EX-GC103/EX-GC103_note.md)

| Mass, $L=32$ | $K_T$ | $\kappa_t(0)$ | $c_T/c_\gamma$ | $K_T/K_N$ | Raw $\Pi(0)$ |
|---|---:|---:|---:|---:|---:|
| 0.2 | 0.39306 | 0.05405 | 2.69670 | 0.0809 | −2.840 |
| 0.5 | 0.38587 | 0.05100 | 2.75062 | 0.0795 | −2.803 |

The comparison uses GC102's $K_N$ and photon units $c_\gamma=1$. T1 and T2 pass. T3 and T5 fail by wide margins. The $L=24$ to $32$ comparison tests volume at fixed lattice spacing. The negative $\Pi(0)$ is the static curvature of a prescribed uniform shear. A dynamical theory must account for its cancellation, and the full constraint system is needed to interpret a physical graviton mass. The historical GC37A comparison in GC103 quotes superseded values. The corrected light scalar result was $0.78$–$0.85c$ with a $2.1\times$ polarization stiffness split. [GC102 normalization](../results/EX-GC102/EX-GC102_results.json) · [Corrected GC37A results](../results/EX-GC37A/EX-GC37A_note.md) · [GC37A/B review](EX-GC37AB_chatgpt_review.md)

### Full frequency response and the pair threshold

With $g_r=|\langle p|A_1|h\rangle|^2$, $\Delta_r=E_p-E_h>0$, and $s_d$ the mode normalization, I evaluated the full response with GC103's static subtraction:

$$
D_R(\omega,k)=\Pi(k)-\Pi(0)
-\frac{2}{s_d}\sum_r\frac{g_r(\omega+i0)^2}
{\Delta_r[\Delta_r^2-(\omega+i0)^2]} .
$$

For reproducibility, the flat eight-component Hamiltonian is $H(p)=m\Gamma+\sum_i H_i(p)$, where $H_i=D_i+D_i^\dagger$ and the incidence from $\tau$ to $\tau+e_i$ is $(-1)^{\sum_{\ell<i}\tau_\ell}(e^{ip_i}-1)$. For transfer $q\hat x$, use $V=(H_z-H_y)F/2$, with diagonal $F_{\tau\tau}=1$ on cells without an $x$ edge and $(1+e^{iq})/2$ on cells with an $x$ edge. The normalized contact vertex is $(H_z+H_y)F^\dagger F/4$. Form the occupied and empty projectors $(1\mp H/E)/2$ with $E^2=m^2+\sum_i4\sin^2(p_i/2)$. Sum the squared Frobenius norm of the projected vertex from the negative band at $p$ to the positive band at $p+q\hat x$. The two transfers of a real cosine give the same integrated response, and cosine normalization reduces this to a single transfer with a Brillouin-zone average. Fit $\Pi(q)-\Pi(0)$ to a quadratic in $\hat q^2$ over $j=1,2,3$, as in the registered estimator.

| Mass, $L=32$ | $j$ | Truncated estimate | Full-kernel root | First coupled gap | $Z=[-\partial D_R/\partial\omega^2]^{-1}$ |
|---|---:|---:|---:|---:|---:|
| 0.2 | 1 | 0.531 | 0.52464 | 0.62190 | 17.66 |
| 0.2 | 2 | 1.07 | 0.683647 | 0.683693 | 0.00182 |
| 0.5 | 1 | 0.541 | 0.53663 | 1.10877 | 19.09 |
| 0.5 | 2 | 1.09 | 1.05103 | 1.14343 | 17.26 |

T4 still fails as registered because its comparator is $2m$. At nonzero $k$, pair creation requires the correct momentum and a nonzero matrix element. The light-mass $j=1$ pole is below the actual coupled gap and has substantial residue in the subtracted linear-response model. The light-mass $j=2$ pole is pinned near the first coupled pair level and has roughly $10^{-4}$ of the first pole's residue. At larger volumes, track both the gap and spectral weight at fixed physical momentum. GC103 measures one polarization in one direction. The long-wave slope and the causal front speed are different observables. [Archived mode records](../results/EX-GC103/records)

## Candidate lattice conditions

### 1. Give photons and both tensor polarizations the same discrete wave operator

With continuous time, define $\hat k_i=2\sin(k_i a/2)/a$. A sufficient quadratic target after constraint reduction is

$$
D_{AB}(\omega,\mathbf k)=Z_T[c_\gamma^2\hat{\mathbf k}^2-\omega^2]\delta_{AB},
\qquad A,B\in\{+,\times\}.
$$

Use the same staggered differences and adjoints in the metric operator and its coupling to sources. With the staggered phases removed, set $P_{ij}=\delta_{ij}-\hat k_i\hat k_j/\hat{\mathbf k}^2$ and use the TT projector $P_{i(k}P_{l)j}-P_{ij}P_{kl}/2$. Include lapse and shift in the unreduced Hessian and verify that it annihilates discrete gauge variations $h_{\mu\nu}=\nabla_\mu\xi_\nu+\nabla_\nu\xi_\mu$. Require two positive-energy TT modes after reduction.

GC34N already gives linear Y1 gravity and a massless scalar the dispersion $\omega=|\hat{\mathbf k}|$. The new benchmark is to couple the counted photon and matter to the same geometry and verify the source normalization. The stencil is isotropic at order $k^2$ and gives $\omega^2/c_\gamma^2=k^2-a^2\sum_i k_i^4/12+O(a^4k^6)$. At fixed $|\mathbf k|$, the quartic term is three times larger along $[100]$ than $[111]$. GC34Z's held-out failures leave exact finite-spacing nonlinear gauge symmetry open. [GC34N results](../results/EX-GC34N/EX-GC34N_note.md) · [GC34Z results](../results/EX-GC34Z/EX-GC34Z_note.md) · [Linearized Regge calculus](https://doi.org/10.1007/s00211-011-0394-z)

### 2. Derive both shear vertices from one spacetime Hodge operator

For induction, test a Euclidean spacetime DK cochain regulator with matched temporal and spatial derivatives in photon units. Generate diagonal and off-diagonal metric vertices, including the second variations, from the same discrete Hodge operator. The target is

$$
D^E_{AB}(q_0,\mathbf k)=Z_T(q_0^2+c_\gamma^2|\mathbf k|^2)\delta_{AB}+O(q^4).
$$

Require a flat stationary background, vanishing uniform shear curvature under one geometric vacuum prescription, and equal positive TT normalization in the rotational limit. The metric determinant is constant along GC103's volume-preserving shear, so a volume term alone cannot cancel the raw curvature. Check positive spectral weight after continuation and use the same lapse and metric normalization for the static comparison. Hypercubic symmetry of the flat regulator motivates this test. The metric vertices and gauge identities decide whether it works. A regulator choice that gives luminality by construction is a benchmark for the counted vacuum. [GC101 geometric weights](../spec/EX-GC101_plan.md) · [GC37A regulator control](../results/EX-GC37A/EX-GC37A_note.md)

### 3. Quantify a quadratic repair as a matched control

Holding $K_T$ fixed, the axial branch needs extra time stiffness of about 0.3390 and 0.3349 at the two masses to become luminal. Its static ratio would remain near 0.08. If $K_N$ is held fixed, a joint light-cone and one-$G$ match instead requires $K_T^{\rm tot}=\kappa_T^{\rm tot}=K_N/4$, about 1.215 and 1.213. In photon units an added Einstein–Hilbert term shifts the tensor time and space coefficients equally, leaving their difference intact. A global clock rescaling shifts photon and tensor speeds together. Use these values as control targets. A proposed counted rule should predict the needed relative corrections prospectively across masses and both polarizations. [GC103 normalization](../spec/EX-GC103_plan.md)

### Discriminating tests

1. Compute the full $2\times2$ TT response along $[100]$, $[110]$, $[111]$ and a generic direction such as $[123]$. Fit the generalized eigenvalues of spatial stiffness against inertia and measure the photon dispersion on the same lattice. Cubic symmetry permits an axial plus/cross split because a $45^\circ$ rotation about the axis is outside the cubic group.
2. Enlarge the volume at fixed physical momentum to resolve poles and their residues. Refine spacing at fixed physical mass and momentum to distinguish an $O(k^2)$ speed or polarization split from $O(a^2k^4)$ dispersion. Record raw uniform curvature, both pole residues and the coupled pair spectral density.
3. Check the quadratic gauge identity, reduced mode count and reciprocal coupling to a conserved source. Compare static and wave normalizations before testing quadrupole radiation. Run unmodified GC103 and linear Y1 first, then the spacetime-regulated sea with its vertices and vacuum prescription fixed in advance.

## Assessment of GC95–GC102

| Experiment | Assessment |
|---|---|
| GC95 | The archived independent review verifies an attractive initial field-induced force in all 12 scored pairs, an exponent of −2.007, and agreement between two tested rays. The frozen amplitude forecast fails. The passive-charge adjustment is a retrospective diagnosis and the force scale is calibrated. [Results review](EX-GC95_codex_review.md) · [Plan review](EX-GC95_plan_codex_review.md) |
| GC96 | The prospective unequal-force ratio supports the passive-charge explanation. The mismatch falls with refinement. The registered pure-power fit forces a zero intercept, so convergence evidence rests on the grid trend and free-intercept fits. [Results](../results/EX-GC96/EX-GC96_note.md) |
| GC97 | The quantitative binding-dependent violation for one-site contacts and the matching-weight control are persuasive within the 1D model. [Results](../results/EX-GC97/EX-GC97_note.md) |
| GC98 | The measured $N^3$ versus $N^2$ Maxwell speed laws and bending distinguish the two weightings in an imposed weak lapse. [Results](../results/EX-GC98/EX-GC98_note.md) |
| GC99 | The specified second-order scalar counting rule has a different gradient-to-time scaling, confirmed by the proposed bending comparison. The result constrains that prescription. [Results](../results/EX-GC99/EX-GC99_note.md) |
| GC100 | The zero crossing near three sites strongly tests the weight exponent in 2D. A physical simplex-support requirement would need geometries with the same exponent and different support. A 3D four-site test remains open. [Results](../results/EX-GC100/EX-GC100_note.md) |
| GC101 | The geometric flux interpretation is better defined. The 1D quantum meson rejects literal $N^2$ flux weighting, with the excess explained by $2W/E$. The geometric $N^0$ cases miss B2 and B3, including the heavy meson at $Q_0/M\simeq0.958$. This measures a uniform-lapse energy derivative. Direct passive acceleration remains unmeasured. [Results](../results/EX-GC101/EX-GC101_note.md) |
| GC102 | The positive inertia and its mass dependence are supported. If the subtracted lapse-only response is treated as an unconstrained inverse propagator at fixed $m>0$, $K_Nk^2-\kappa_t(0)\omega^2+\cdots$ implies a branch below the finite pair gap at sufficiently small $k$. The sampled momenta and out-of-range truncated frequencies leave that regime open. Lapse/shift constraints or another mechanism would be needed to remove it as a physical scalar. [Plan](../spec/EX-GC102_plan.md) · [Results](../results/EX-GC102/EX-GC102_note.md) |
