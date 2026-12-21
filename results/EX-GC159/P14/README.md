# EX-GC159-P14 — Does counting prevent microscopic concentration?

2026-12-20 · CVM · EXPLORATORY · ChatGPT / Codex · 0 simulation core-hours

[P13](../P13/README.md) · [GC128 counting plan](../../../spec/EX-GC128_plan.md) · [Log](../../../archive/explore_LOG_to_2026-12-21.md)

**Decision.** No bound on connection contrast follows from the audited counting rules. Even adding a fixed ratio limit between neighbours leaves a shrinking low-energy family in P13's refinement test. The distinction is between a limit on each step and a limit on the total deformation that many steps can accumulate. This is a result for the P12 scalar model and specified vacuum costs. The full counted vacuum determinant has not been evaluated here.

## 1. What the earlier work actually fixed

| Record | What it fixes | What remains free |
|---|---|---|
| [GC121](../../EX-GC121/EX-GC121_note.md) and [GC127](../../EX-GC127/EX-GC127_note.md) | Four-volume, or the trace direction in the linear calculation | Shape at fixed determinant. GC127's weak response does not set a maximum strain. |
| [GC128 Stage 0](../../../spec/EX-GC128_plan.md) | One unit of proper volume per event, a common proper-unit rule, and a sum of local contributions | The clock and spatial packing. Derivative factors use inverse proper lengths, not a number of outgoing channels. |
| [GC128 engine](../../../src/exgc128_vac.py) and [geometry code](../../../src/exgc128_geom.py) | In the two-dimensional Euclidean test, unit vertex weights, twice the identity for the triangle weight, and a Whitney matrix for edges | Continuous metric and angle data enter the edge matrix. The finite strains tested and numerical safeguards are not physical bounds. |
| [P6](../P6/README.md) and [P7](../P7/README.md) | P6 distinguishes counts from reconstructed integration volumes. P7 gives every event the same measure. | P7 adds independent positive link data. P12 further assumes a spatial interpolation, a transfer direction and a vacuum stiffness. |

**An exact example.** At uniform v the three proper spatial lengths $e^{-v}$ and fourth length $e^{3v}$ have product one for any real v. Integer event count is unchanged. In GC128's two-dimensional element formula, take a right triangle of legs a and $1/a$. Its area is always 1/2. For the two basis functions increasing along the legs, the diagonal stiffness entries from area times squared gradient are $1/(2a^2)$ and $a^2/2$. Their ratio is $a^4$. The Whitney diagonal for the edge along the first leg is $(3/a^2+a^2)/12$ using the code's barycentric integrals. Even the same three vertices and one triangle allow unbounded weights. This illustrates freedom in a local element, not a claim about the determinant of an assembled random complex.

A uniform example alone says nothing about neighbouring differences. In GC128 the metric may vary with position at unit determinant. In P12 the scalar v is assigned independently subject to zero mean. P13's isolated deep site with compensating background respects this constraint. Using the corrected fourth link to enforce the geometric incident product exactly still allows arbitrarily large contrasts. The rule for summing local energy permits shape penalties but supplies no particular one.

**Could integer interaction counts change this?** A fixed number of neighbours does not bound a positive real weight. If an event instead had M discrete opportunities, each active direction had at least one, and amplitudes were proportional to those allocations, the ratio of active amplitudes would be at most M. None of that allocation law follows from one event per volume. Allowing zero allocations also creates a connectivity problem. Simply making all four amplitudes positive integers in units where their product is one forces all four to equal one.

## 2. Fixed-spacing check on the 64³ box

Test an extra restriction for illustration only. Allow at most a factor of two between the temporal link amplitudes at adjacent spatial sites. With $t_4=e^{-3v}$ this imposes $|\Delta v|\le\log(2)/3$. This number was not derived from CVM.

Reuse the [P13 sums](../P13/trials.csv) with unit mass, K=1/4, V=64³, $G_0=0.24920328389380497$ and $r=G_1/G_0=1-(1-1/V)/(6G_0)$. For the one-site scalar trial with $v_i=-dG_{i0}/G_0$, the maximum adjacent step is $d(1-r)$. Indeed a first difference of G solves a discrete dipole equation. Away from its two poles it is harmonic, so its extrema are at the poles. The trial energy is

$$
U(d)=\frac{Kd^2}{2G_0}+2\,\mathrm{asinh}\left[\frac12\sqrt{(1+6e^{-d(1+r)})e^{-6d}}\right].
$$

| Trial | Depth d | Largest temporal ratio | Energy |
|---|---:|---:|---:|
| Uniform scalar and flat geometry | 0 | 1 | 0.962424 |
| One site with ratio limit | 0.345470 | 2 | 0.817795 |
| P13 one-site comparison | 0.700000 | 4.07337 | 0.469879 |

Use $d=\log(2)/[3(1-r)]$ for the middle row. The extra restriction excludes the old deepest example but leaves a one-site trial below the flat state. **This comparison does not determine the constrained minimum.** An extended state might beat it. P13's 21% bound cannot be reused after changing the admissible set.

## 3. A stronger test — spread the deformation over more steps

Retain P13's fixed physical box and reference mass m, dimensionless step h, $\mu=mh$, $K=\kappa h^2$ and physical energy equal to step energy divided by h. Let any fixed positive adjacent log limit be D. Instead of a jump, use a ramp in graph distance j from the centre,

$$
w_j=-\max(b-\delta j,0),\qquad v_j=w_j-\bar w,\qquad
0<\delta<D,\qquad b=2\log(1/h).
$$

The mean adjustment enforces the original zero-sum constraint and changes no differences. The support of w has radius $O(b/\delta)$ steps, so its physical radius tends to zero. Its mean is $O(h^3 b^4)$ for fixed delta. Every neighbouring temporal ratio is at most $e^{3\delta}$ and all spatial midpoint log changes are likewise bounded. One can make delta arbitrarily small but fixed.

* **Vacuum.** Only $O(b^3)$ edges have nonzero differences. Hence the physical gradient energy is $O(\kappa h b^3)$ and vanishes. The same argument holds for any nonnegative fixed per-edge function of the log difference that vanishes at zero, is bounded on the allowed small interval and carries the same physical prefactor proportional to h. This includes steep nonlinear penalties with unchanged small-gradient normalization.
* **Matter.** A unit vector on the central site has bounded spatial numerator and temporal denominator $e^{6b+o(1)}$. Its physical gap is at most a constant times $e^{-3b}/h$, which vanishes. With the exact incident-product correction $-3v_i+(Lv)_i/4$, the extra log term stays bounded by $6\delta/4$. The conclusion survives. If the temporal ratio is constrained after this correction, choose $6\delta$ below the allowed log ratio.
* **Smooth comparison.** For any uniformly bounded $|v|\le M$ in the original rule the mass term gives a physical gap at least $2\,\mathrm{asinh}(mh e^{-3M}/2)/h$, tending to $m e^{-3M}>0$. The shrinking trial eventually beats every such family at positive m.

Therefore a fixed local contrast limit cannot by itself prevent the vanishing minimum energy under this scaling. The proof does not cover a cost that depends on the absolute shape, has a separate physical length scale, couples distant sites, or comes from a full vacuum spectrum. A fundamentally fixed event size does not require taking h to zero.

## 4. Decision for the next investigation

A bound on absolute clock deformation would block this particular runaway by the mass inequality. It would not establish a finite radius and could introduce a preferred clock. Do not add one by hand.

**Recommended next check.** Return to the counted vacuum energy. P12 retained a smooth quadratic gradient cost and an occupied gap above the vacuum. It left out the geometry dependence of the vacuum spectrum beyond that approximation. On a tractable regular lattice derive the change of the existing vacuum determinant for a local deformation relative to flat links, keeping the original field content, regulator and sign explicit. Separate the raw result and any previously prescribed uniform subtraction. Test whether the cost survives widening the deformation into a ramp. Avoid adding the same weak-gradient contribution twice. A positive cost on one sharp defect alone is insufficient.

No entropy balance, Einstein equation, new fitted stiffness or physical cutoff entered. All calculations were analytical or direct substitutions into existing sums. No simulation ran. Earlier results stand and closure remains with the PI.
