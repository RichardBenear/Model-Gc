# EX-GC159-P7 — Can CVM start with equal events and relations?

2026-12-20 · CVM · Exploratory analytical construction · ChatGPT / Codex · 0 simulation core-hours

[Volume audit](../P6/README.md) · [GC159 plan](../../../spec/EX-GC159_plan.md) · [Assumptions audit](../assumptions_audit.md) · [Exploration log](../../../explore/LOG.md)

**Answer.** Yes, equal event weights and relational couplings can support a matter operator with a nontrivial long-distance metric. The three principles alone do not determine that operator, guarantee a single metric for all matter, or select how the relations respond to matter. The most useful test is whether the volume inferred from propagation agrees with the number of events after averaging over microscopic structure.

## 1. What follows from the three principles

1. Each elementary event contributes the same proper four-volume $v_0$. For a set S of events, $V(S)=v_0 |S|$. Set $v_0=1$ below. There are no fractional event weights.
2. Rules read only the relations, their internal data and fields. Relabelling all events and their incident data together must preserve predictions.
3. Geometry is read from the collective behaviour of those relations and counts. There are no independently supplied cell volumes, distances, metric tensor or continuum coordinates in the microscopic operator.

Counting gives a natural inner product $\langle f,g\rangle=\sum_i f_i^*g_i$ and permits a site-independent mass term. Taking that inner product and a constant bare mass for a species are choices. A scalar can still depend on local coordination without violating relabelling symmetry. Even if we require a constant mass, the kinetic law remains free.

**Simple insufficiency proof.** On a completely symmetric graph with identical links, a relabelling-invariant scalar matrix has one diagonal entry and one off-diagonal entry. Its spectrum has at most two distinct values. Equal event count and a purely relational operator do not even ensure a four-dimensional continuum of wavelengths. Structure in the relations is essential. The requirement to recover geometry must be tested.

This investigation treats a family of *static Euclidean* event networks, as in the earlier determinant studies. It does not assume a causal order, a physical time evolution or a quantum vacuum. No Einstein equation, entropy extremum, Newton constant or area entropy density enters.

## 2. A concrete construction without a volume array

Take a finite periodic relation graph with four commuting, invertible neighbour maps $S_a$. In each direction an event has a forward and a backward link. A positive amplitude $t_{ia}$ belongs to the undirected link from i to $S_a i$. Each direction has an opposite and a consistent global orientation. Relabellings transport these data as well. A direction index is an internal link type. Integer coordinates used in the calculations below are just counts of successive steps along the maps.

**Added structure.** This is a highly ordered four-direction graph with weighted links, a common frame and a chosen Euclidean spin representation. It already supplies dimension, connectivity and directions. The amplitudes carry shape information. None is derived from three abstract principles. They can be chosen from a finite set, as in the alternating example. No input tells an event its own cell volume.

For a scalar f take

$$
E_s(f)=\frac12\sum_{i,a} t_{ia}^2 |f_{S_a i}-f_i|^2+
\frac{\mu^2}{2}\sum_i |f_i|^2 .
$$

The massless kernel is positive semidefinite, kills constants and has zero summed output because every edge contributes equal and opposite fluxes. Use periodic boundary conditions for these checks.

For a four-component spinor take a Wilson-type operator $K_m=mI+B+W$ with Hermitian Euclidean gamma matrices, $\{\gamma_a,\gamma_b\}=2\delta_{ab} I$. Write $i\pm a=S_a^{\pm1}i$ and $t_a^-=t_{i-a,a}$, $t_a^+=t_{ia}$.

$$
(B\psi)_i=\frac12\sum_a \gamma_a(t_a^+\psi_{i+a}-t_a^-\psi_{i-a}),\qquad
(W\psi)_i=\frac12\sum_a[t_a^+(\psi_i-\psi_{i+a})+t_a^-(\psi_i-\psi_{i-a})].
$$

Thus $B^\dagger=-B$, $W^\dagger=W\ge0$ and $W1=0$. At zero mass a constant spinor survives with periodic transport if the directed fluxes close, $\sum_a\gamma_a(t_a^+-t_a^-)=0$. Generic arbitrary edge weights need not pass this test. All examples below do. The Wilson coefficient is chosen as one. This is a new analytic candidate, not a rerun of [GC137b](../../../src/exgc137b.py).

In [P6](../P6/README.md) an existing geometry-weighted mass could be made constant by a field transformation while its cell volumes remained hidden in the links. Here the operators start from the event list and amplitudes directly. A rule for generating the amplitudes remains necessary. Inferring them from a desired metric would make the geometry test circular.

## 3. First success — a shared metric on slowly varying links

For constant links, count wavelengths in event steps. For the scalar and massless spinor respectively,

$$
\lambda_s(k)=4\sum_a t_a^2\sin^2(k_a/2),\quad
K_0(k)=i\sum_a\gamma_a t_a\sin k_a+\sum_a t_a(1-\cos k_a)I .
$$

The leading quadratic forms of $\lambda_s$ and $K_0^\dagger K_0$ both equal $\sum_a t_a^2 k_a^2$. Terms of order $k^4$ need not agree. The coefficient matrix $Q=\mathrm{diag}(t_a^2)$ is the inverse metric inferred by low-momentum probes in step coordinates. Its implied four-volume density is $1/\sqrt{\det Q}=1/\prod_a t_a$. With one event per unit step cell, agreement with counting requires $\prod_a t_a=1$ after a single common choice of units. **The count by itself does not impose this compatibility condition.**

For a curved example let x- and y-link amplitudes be $e^{\sigma(z)}$ and $e^{-\sigma(z)}$ on layer z. The remaining z and fourth-direction amplitudes are one. Each link strength is constant along its own direction, so closure holds exactly. The product is one. If the variation scale is many steps and the probes resolve it while remaining long compared with one step, the inferred line element to leading order is

$$
ds^2=e^{-2\sigma(z)}dx^2+e^{2\sigma(z)}dy^2+dz^2+dw^2 .
$$

Its density is exactly one in this continuum readout. The scalar divergence operator has the stated coefficients because the x and y strengths vary only across layers. The spinor principal symbol gives the same quadratic form. For this diagonal frame the continuum contracted spin connection in the z direction is proportional to the derivative of the log product of the two transverse scale factors, which vanishes. A general curved spin connection is not derived.

This is genuine curvature in the readout. For transverse scale factors $a=e^{-\sigma}$ and $b=e^\sigma$, the sectional curvatures in the xz, yz and xy planes are $-a''/a$, $-b''/b$ and $-a'b'/(ab)$. Their sum is $-(\sigma')^2$, hence $R=-2(\sigma')^2$ in the convention where a sphere is positive. A spatially varying link pattern can therefore encode curvature while every event keeps its assigned volume. The pattern was specified for this existence example. Matter has not generated it.

## 4. Decisive counterexample — equal local volumes need not survive averaging

Alternate two kinds of layers on an even periodic graph. Compare wavelengths much longer than the two-layer period. Keep the z and w links equal to one.

| Layer | x amplitude | y amplitude | Local product |
|---|---:|---:|---:|
| A | 2 | 1/2 | 1 |
| B | 1/2 | 2 | 1 |

All event weights are one. The two transverse directions interchange under a one-layer translation and exchange of x and y. There is no net transverse preference. Every constant-field closure test above passes. Each layer passes the product test. This is deliberately a rough pattern, outside the smooth approximation.

**Scalar.** For small x momentum at zero other momentum the two layer diagonal entries acquire $t_x^2 k_x^2+O(k_x^4)$. At zero momentum the z Laplacian has the constant mode and a staggered mode separated by 4. Mixing changes the acoustic eigenvalue only at fourth order. The coefficient is therefore the mean of the two squares, $(4+1/4)/2=17/8$.

**Spinor.** At zero momentum the constant subspace has zero massless eigenvalue and the staggered subspace has Wilson gap 2. The linear x term projected onto the constant subspace is $i\gamma_x(5/4)k_x$. Eliminating the gapped mode changes this first-order operator only at second and higher order. The low singular value squared therefore has coefficient $(5/4)^2=25/16$. Equivalently, in the squared operator the mixing with the gapped block cancels the variance term. The y calculation is identical. Along z and w the low coefficients are one for both species.

| Long-distance diagnostic | Scalar | Spinor |
|---|---:|---:|
| x or y quadratic coefficient | 17/8 = 2.125 | 25/16 = 1.5625 |
| Propagation scale relative to w | 1.45774 | 1.25000 |
| Implied volume per event from Q | 8/17 = 0.47059 | 16/25 = 0.64000 |
| Assigned volume per event | 1 | 1 |

Here the two-layer unit cell spans two step units in z and contains two events. Both inferred volumes are expressed per original step cell. These are Euclidean kinetic scales, not measured physical speeds. The common w coefficient fixes the comparison. A single global calibration cannot remove the relative discrepancy.

For any finite periodic sequence of positive transverse amplitudes with unit z links the same projection gives

$$
Q_{s,xx}-Q_{f,xx}=\langle t_x^2\rangle-\langle t_x\rangle^2=\mathrm{Var}(t_x).
$$

This statement applies to the specified pair of operators and layered limit. For reciprocal x and y links, $\langle t\rangle\langle 1/t\rangle\ge1$ and $\langle t^2\rangle\langle 1/t^2\rangle\ge1$, with equality only for constant positive t. The microscopic volume product and closure thus fail to protect the macroscopic count and a common geometry, even with exact arithmetic. This is a counterexample to sufficiency, not a no-go theorem for CVM.

## 5. A possible extra rule and its limit

Require the scalar kinetic energy to be $\|K_0 f\|^2$ on a common multiplet, or more precisely $\|K_0\Psi\|^2$ for a four-component bosonic test field. This gives positive energy and the same squared spectrum by construction. It generates two-step terms and cross terms. It is **not** yet a one-component scalar rule on an arbitrary graph. It demonstrates what a common kinetic generator buys and what it leaves open. On the alternating example the shared inferred volume is still 0.64. Simply dividing Q by its determinant to force unit volume would change the physical propagation law unless the same operation arose from the dynamics. Do not count that as a solution.

The more demanding hypothesis is that the microscopic relations admit a common coarse transport law whose volume agrees with the count at every resolved scale. This is a proposed additional principle to investigate, not a property established here.

## 6. Equal counts still allow a uniform response

A separate exact control uses a two-step cycle in each direction with distinct forward and backward wrapping links, antiperiodic in all four directions. Take $t=(e^s,e^{-s},1,1)$. Its product is always one. Each allowed momentum has components $\pm\pi/2$. The log absolute determinant per event is

$$
F_m(s)=2\log\left[(m+2+2\cosh s)^2+2+2\cosh(2s)\right].
$$

Consequently $F_m''(0)=8(m+6)/[(m+4)^2+4]$. With the [P5](../P5/README.md) comparison masses 0.3, 0.6, 0.9, 1.2 and weights $1,-2,9/7,-2/7$, the weighted result is **+0.04745518 per event** in this strain convention. The result is for the new regular graph and a tiny torus. It is not comparable numerically to P5's different shear and substrate. It refutes automatic zero response on every finite equal-count system. It cannot establish a bulk stiffness or distinguish a wrapping effect from a cutoff effect. No subtraction was used.

## 7. Decision for GC159

| Requirement | Analytical status |
|---|---|
| Equal event measure and relation-only matrix elements | Explicit construction, given the additional graph and field structure |
| Common curved geometry with fixed volume | Leading-order existence example in a smooth sector |
| Independent matter species and counting agree after averaging | Fails for alternating links under the tested operators |
| Four-dimensional Lorentzian geometry, time and local spatial balls | Open. Four Euclidean directions and the frame were supplied |
| Dynamics choosing the relations and responding to matter | Missing |
| Positive physical vacuum, entanglement stationarity and stability | Untested. No entropy was computed |

This construction has no Einstein equation, entropy maximization, fixed G or fitted area coefficient. It is a kinematic screen. It does not qualify as a full candidate under the [GC159 criteria](../../../spec/EX-GC159_plan.md). Event counts are not entanglement entropy.

**Next paper test.** Work with the two-layer cell first. Seek one relational operation for transporting matter through a block, fixed before examining species, followed by independent scalar and spinor readouts. Require (i) constant-field closure, (ii) agreement of the leading propagation coefficients relative to the same reference direction, (iii) reconstructed volume equal to counted volume, and (iv) preservation of nonconstant smooth curvature. Compare varying contrasts including the zero-contrast limit. Test a period-four pattern and a rotated block so the rule cannot depend on knowing the special two-layer ordering. Reject any solution that inserts a metric, renormalizes each species independently, or erases every variation. A matter-to-relation update and temporal structure would still be needed afterward.

No numerical model was run and no existing score was changed. PI closure remains open.
