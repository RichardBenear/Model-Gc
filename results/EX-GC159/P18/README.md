# EX-GC159-P18 — Can internal matter stress replace the missing boundary forces?

2026-12-20 · CVM · EXPLORATORY · ChatGPT / Codex designed and performed the analysis · 0 simulation core-hours

**No for the tested matter and P17 background.** An internally supported sheet and a stationary scalar mode both push the mean spatial shape the wrong way. A stronger obstruction comes from the clock. The old source was a signed contrast. Replacing it with ordinary positive matter adds a mean clock response far larger than the vacuum can cancel on those profiles. A contrast relative to a physical background is still possible, but the background must satisfy its own equations. This is a necessary-condition test on archived solutions, not a new coupled evolution.

[P17](../P17/README.md) · [Earlier stress audit](../discrete_stress_cancellation.md) · [Arithmetic](stress.py) · [Results](results.json) · [Log](../../../archive/explore_LOG_to_2026-12-21.md)

## 1. Which forces are missing?

Use P17's log metric entries $A$ for the clock, $B$ normal to the sheet and $-(A+B)/2$ twice transversely. Each proper length has half its log metric as log length. Put $C_j=\cos(2\pi j/64)$ and denote by $g_A,g_B$ the gradients of the shape-subtracted vacuum cost. The P17 source was $J\sum_j C_j A_j$. Its derivatives have zero mean. With the two mean shapes held fixed P17 found

$$
g_A=-JC+\bar g_A+r_A,\qquad g_B=\bar g_B+r_B .
$$

The residual components r are bounded by the archived maximum. To remove the external source and free the means while retaining this geometry, matter must supply

$$
F_A=JC-\bar g_A-r_A,\qquad F_B=-\bar g_B-r_B .
$$

If the old source remains and only extra support is sought, an added stress must instead supply the uniform corrections without changing the nonuniform balance. These are different tests. An externally maintained signed source already presupposes a support or reference system.

## 2. What the complete stress contributes

For a stationary system use the clock and strain work convention of [GC159-L](../counted_gap_response.md). Let $\rho$ denote rest-frame energy density and $p_n,p_t$ the normal and mean transverse pressures, including binding and support. In the static continuum readout, energy variation per coordinate volume is $N\sqrt{\gamma}(\rho\,\delta\ln N-\sum_i p_i\,\delta\ln l_i)$. Here $N\sqrt{\gamma}=1$. Therefore

$$
F_A=(\rho+p_t)/2,\qquad F_B=(p_t-p_n)/2 .
$$

This is a stress-work interpretation with a chosen time direction. The discrete scalar calculation below does not require it.

For a complete localized stationary body in flat space, conservation and zero surface traction imply zero integrated spatial stresses by integrating $\partial_k(x^i T^{kj})$. Thus its integrated $F_B$ vanishes to leading order, **but its integrated clock load is half its energy**. The factor one half comes from varying the log squared clock. The flat identity does not set either curved, finite-box integral to zero. Uniform isotropic pressure gives $F_B=0$ exactly and cannot supply the missing positive B term.

The [GC159-M](../discrete_stress_cancellation.md) result $E_4-E_2$ is a spatial trace on a different deformation path. It does not determine the normal minus transverse stress. For a diagonal proper-length extension of the [GC75 stencil](../../../src/exgc75_stencil.cpp), each static squared-gradient term has one inverse squared length and each nonnegative quartic Gram minor has two. At fixed B and determinant, each transverse inverse squared length contributes a factor $e^{A/2}$, and the normal one is independent of A. Hence these terms contribute nonnegative A derivatives, even when binding is included in the same static field. This sign check assumes site-local metric weights. It is not a new knot simulation or a claim about every microscopic coupling.

## 3. Clock obstruction independent of the detailed distribution

For any nonnegative clock load F its cosine coefficient satisfies

$$
|2\langle CF\rangle|\le2\langle F\rangle .
$$

P17's source projection fixes that coefficient to J, so the mean must be at least J/2. This applies to the above stress model whenever $\rho+p_t\ge0$. It does not require pressure to vanish. A more restrictive pure cosine plus constant would need mean at least J. Even allowing arbitrary higher harmonics, the required means fail the weaker bound.

| Clock amplitude | Required mean A / J | Required mean B / J | Minimum mean A / J for nonnegative load |
|---:|---:|---:|---:|
| 0.05 | 0.000973 | 0.011420 | 0.5 |
| 0.15 | 0.002877 | 0.034401 | 0.5 |
| 0.30 | 0.005324 | 0.069501 | 0.5 |
| 0.50 | 0.006542 | 0.116803 | 0.5 |

On all four profiles **31 of 64** required A components are negative even allowing the recorded residuals. The largest residual divided by J is 0.000124. This leaves a mean mismatch of at least 0.493 J at every level. It cannot be repaired by changing the strength of a positive population.

There is a weak-source implication even if the shape is allowed to readjust. At flat space the LNO vacuum is constant along every homogeneous shape change. Translation symmetry decouples uniform and nonuniform modes at quadratic order. Consequently its mean force is second order for a regular deformation of order J. Complete positive rest matter producing a cosine of order J brings a mean load at least of order J. No regular linear continuation of this kind through a flat empty periodic background can balance both without a further contribution. This argument excludes neither a different background nor a nonanalytic branch.

## 4. Explicit checks of internal support and a discrete eigenstate

**Conserved sheet.** Choose a nonnegative density $\rho=2J(1+C)$ and no transverse pressure. This gives the desired clock harmonic with the smallest constant offset for a pure cosine. Determine the normal pressure from static stress conservation, with zero traction at the density node $z=\pi$ and reflection about the centre. In phase coordinates,

$$
p_n'=-F_A A'-F_B B',\qquad
p_n(z)=e^{B(z)/2}\int_z^\pi J(1+\cos s) A'(s)e^{-B(s)/2}\,ds .
$$

This is a force-balanced stress profile in the prescribed field. No microscopic equation of state or entropy rule is assumed. For $A=-a\cos z+O(a^2)$ one gets $p_n=Ja(1+\cos z)^2/2+O(Ja^2)$ and $\bar F_B=-3Ja/8+O(Ja^2)$. It is precisely of the order sought in P17 but has the wrong sign. An arbitrary added multiple of $e^{B/2}$ would be a boundary traction. It is not selected by local conservation, and changing it would leave the clock mismatch.

**Discrete scalar.** Use the P12 unit-mass stationary scalar at zero transverse momentum on each actual P17 profile. For periodic differences D, $c_j=e^{-(B_j+B_{j+1})/2}$, $T_j=e^{-A_j}$, solve $(I+D^T cD)f=\lambda T f$ with $f^TTf=1$. Write $u_j=c_j(Df)_j^2$ and $d=\sqrt{\lambda(4+\lambda)}$. Differentiating the transfer gap gives

$$
F_{A,j}=\lambda T_j f_j^2/d,\qquad F_{B,j}=-(u_j+u_{j-1})/(2d).
$$

Both signs are exact for this operator. The mode is internally stationary on the given geometry. It is not a complete interacting bound knot. Normalize both scalar derivatives by the scalar's own positive A harmonic to compare ratios without a coupling fit.

| Amplitude | Required B / J | Supported sheet mean B / J | Scalar mean B / harmonic | Scalar mean A / harmonic |
|---:|---:|---:|---:|---:|
| 0.05 | +0.01142 | −0.01840 | −0.00415 | 0.59457 |
| 0.15 | +0.03440 | −0.05331 | −0.00693 | 0.55421 |
| 0.30 | +0.06950 | −0.10168 | −0.00978 | 0.54073 |
| 0.50 | +0.11680 | −0.16079 | −0.01284 | 0.53399 |

The scalar also changes nonuniform B forces. Matching one harmonic is insufficient. The mean test already rules out exact balance on the old geometry.

## 5. Decision and reproducibility

**Next investigation.** Test a closed system with a nonempty reference state. First derive its uniform equations including the clock, spatial stress and any vacuum or boundary contribution. A homogeneous subtraction of a positive rest load would hide the problem. If a reference solution exists, redistribute a fixed total population and recompute the change in the mean forces through second order, including binding and support. A difference of two positive states can be signed. If no static periodic background is available, compare with explicit external traction or a dynamical background before interpreting a local contrast as an isolated body.

Run **python stress.py** with NumPy and SciPy next to this note. The script reads [P17 results](../P17/results.json), group actual, and uses all four accepted states. Local input matched the repository. Piecewise linear log metrics and 64 versus 128 subdivisions per interval give pressure differences below 1e−6 in units of J. Scalar uniform derivatives agree with independent gap differences within 8e−11 absolute. No evolving fields, new vacuum solves, fitted gravity or entropy condition. Prior scores stand. PI closure remains open.
