# EX-GC159-P9 — Can vacuum connections choose when to stop relaxing?

2026-12-20 · CVM · EXPLORATORY · ChatGPT / Codex · 0 simulation core-hours

[P8](../P8/README.md) · [Plan](../../../spec/EX-GC159P_plan.md) · [Log](../../../archive/explore_LOG_to_2026-12-21.md)

**Decision.** Conservative local exchange can reveal a pause between two scales. The connections keep changing through the pause. Detecting it requires an extra collective rule, and a single smooth wave has no pause at all. Keep the diagnostic for scale separation. Reject this mechanism as a sufficient law for stable geometry.

## 1. Local exchange and two controls

Take the raw P7 layers, with no P8 filter. The log strengths in x and y are $u_z,-u_z$, z and w strengths are one, and each event still counts once. Use periodic boundaries. Let dimensionless relaxation time t count exchange in units of the inverse common rate. It is an auxiliary parameter, with no identification as physical time. Write

$$
\dot u_z=u_{z+1}-2u_z+u_{z-1}=-(Lu)_z,\qquad u(0)=s.
$$

Each pair exchanges equal and opposite increments. Summing conserves the mean. Applying the same exchange to both log strengths preserves reciprocity, the pointwise unit product and P7 constant-field closure. The same linear operation preserves zero trace of matrix logs in P8's shared transverse frame. The quantitative tests here use diagonal layers.

**Free exchange.** A mode of step frequency q decays by $\exp(-\lambda t)$ with $\lambda=4\sin^2(q/2)$. With $V=\langle (u-\bar u)^2\rangle$ the log variance, $\dot V=-2\langle (u_{z+1}-u_z)^2\rangle$. Thus only a constant is stationary on this connected cycle. A balanced AB texture decays as $e^{-4t}$ and AABB as $e^{-2t}$. Any single slow sinusoid also vanishes eventually. Changing the overall exchange rate only rescales time.

**Restoration toward original relations.** Adding $\kappa(s-u)$ with positive constant $\kappa$ conserves the initial mean along this trajectory and gives a stable equilibrium with response $\kappa/(\kappa+\lambda)$. This introduces a memory of the raw links and a free ratio of rates. Every finite-frequency component survives. For any nonconstant reciprocal texture the scalar and spinor x coefficients still differ by $\mathrm{Var}(e^u)$ from P7. Very long slabs pass almost unchanged. A stable equilibrium alone does not solve the problem.

## 2. One collective stopping proposal

Measure the loss of log variance per logarithmic time interval under free exchange,

$$
D(t)=-t\dot V=2t\sum_j \lambda_j W_j e^{-2\lambda_j t},
$$

where $W_j$ is the initial mean square of the jth orthogonal nonconstant mode. This is available from the step differences above, without supplying any wavelength to the rule. Look for the **first strict local minimum after a maximum**. If absent, return no selected scale. This prescription is unchanged by multiplying every exchange rate by the same factor, in the sense that the selected configuration is identical. It assumes a common start, a global average, a monitored history and a decision to freeze. Free exchange supplies none of the freezing dynamics. D is a diagnostic, not thermodynamic or entanglement entropy.

For a single nonconstant frequency D has one maximum at $1/(2\lambda)$ and no minimum. A constant has D identically zero and needs no change. For two frequencies with ratio $r=\lambda_f/\lambda_s>1$ and $x=2\lambda_s t$, stationary points satisfy

$$
\frac{W_f}{W_s}=\frac{1-x}{r(rx-1)} e^{(r-1)x},\qquad 1/r<x<1 .
$$

The log derivative of the right side is $(r-1)[1-1/((1-x)(rx-1))]$. Its sign can change twice only if $(r-1)^2/(4r)>1$. Hence **a pause requires $r>3+2\sqrt2$**, and even then the weight ratio must lie strictly between the two turning values. For long waves this requires a wavelength ratio exceeding about 2.414. This is a two-frequency statement only. The pure AAAABBBB pattern has rates $2\pm\sqrt2$, exactly at the limiting ratio. It has no pause. No such pattern alone tells the rule whether to retain curvature or erase texture.

## 3. Mixed-scale check

Use $a=\log 2$ and superpose a balanced square wave of period N (first half +a, second half −a) and $ba\cos(2\pi z/P)$ with P a multiple of N. Both enter together. The labels fast and slow are used only for evaluation. For N divisible by four the square wave has odd harmonics $j<N/2$ with

$$
q_j=2\pi j/N,\quad W_j=\frac{8a^2}{N^2\sin^2(\pi j/N)},\qquad W_s=b^2a^2/2.
$$

For the slow component alone P7 gives $R=-2(u')^2$ in its smooth readout. Its retained fraction is $e^{-2\lambda_s t_*}$. This does not measure total curvature. The last column compares residual texture mean squared step difference to the surviving slow mean squared step difference. It is a gradient diagnostic, not a curvature formula at the cutoff.

| N | P | b | Pause time | Slow curvature retained | Fast / slow gradient power |
|---:|---:|---:|---:|---:|---:|
| 8 | 128 | 1 | 6.8694 | 96.74% | 13.72% |
| 8 | 64 | 1 | 5.6215 | 89.74% | 15.96% |
| 8 | 32 | 1 | 4.7942 | 69.18% | 13.68% |
| 8 | 16 | 1 | none found | — | — |
| 32 | 512 | 1 | 104.6601 | 96.90% | 13.75% |
| 32 | 128 | 1 | 72.1382 | 70.64% | 14.36% |
| 8 | 128 | 0.1 | 11.3093 | 94.70% | 7.72% |
| 8 | 128 | 2 | 5.4433 | 97.41% | 18.11% |
| 8 | 128 | 10 | none found | — | — |

Quadrupling both periods shifts the selected time by about a factor of 15.2 and leaves similar attenuation. The rule adapts in these examples. Overlapping scales and unequal strengths can defeat it. A pause alone gives no specified accuracy.

## 4. What the two matter probes actually see

Apply P7's independent long-wave readouts to a periodic log profile h,

$$
v_s=[\langle e^{2h}\rangle\langle e^{-2h}\rangle]^{-1/2},\qquad
v_f=[\langle e^h\rangle\langle e^{-h}\rangle]^{-1}.
$$

For N=8, P=128, b=1 the first maximum, minimum and second maximum occur at 0.82110, 6.86940 and 207.54746. At the minimum the original square wave's fundamental retains 1.788% of its amplitude.

| Profile used for the probe | Scalar volume | Spinor volume |
|---|---:|---:|
| Raw square wave alone | 0.470588 | 0.640000 |
| Residual square wave alone at the mixed pause | 0.999738 | 0.999869 |
| Full mixed profile at the pause across many whole periods | 0.656989 | 0.797627 |

The middle row isolates the microscopic error by holding the slow background constant. A constant log offset cancels out of each volume. **It is not a direct finite-wavelength probe of the mixed system.** The last row averages over the very geometry we wanted to retain. It fails the global volume and common-geometry tests. A physical claim about an intermediate window would need to probe the full profile at wavelengths between N and P. The small volume errors in the middle row coexist with appreciable residual gradients because derivatives emphasize short wavelengths.

## 5. Reproduction and decision

Closed-form mode sums evaluated by arithmetic and scalar root finding only. No lattice evolution or stochastic simulation. To reproduce the table use the following pseudocode with angles in radians.

~~~text
modes = (lambda, W) pairs above including the slow cosine
g(t) = sum(lambda * W * (1 - 2*lambda*t) * exp(-2*lambda*t))
scan from 0.001 multiplying by 1.01 up to 1/min(lambda)
bisect each sign change of g 50 times
take the first negative-to-positive crossing as t_star
gradient ratio = sum_fast(lambda*W*exp(-2*lambda*t_star))
                 / (lambda_s*W_s*exp(-2*lambda_s*t_star))
h(z) = sum_fast(sqrt(2*W_j)*sin(q_j*(z+0.5))*exp(-lambda_j*t_star))
evaluate both volume formulas over one period with h
repeat with h + b*a*cos(2*pi*z/P)*exp(-lambda_s*t_star)
~~~

The scan checks examples and can miss closely spaced roots. Absence in the mixed table is a search result. The single- and two-frequency exclusions above are analytic. A separate direct Fourier projection of the initial layer lists reproduced the residual volumes and checked the derivative at the reported minima. No simulation time was charged.

**Recommended next test.** Before adding another stopping rule, compute the scalar and spinor response of the full mixed background to localized probes of several widths. Compare each against the same probe on the retained slow background alone, without fitting a species scale. Use the 8/128 and 32/512 pairs and an overlapping control. Establish whether a common local geometry is observable and whether errors shrink as the scale separation grows. If this fails, a more elaborate clock cannot by itself validate the proposed geometry. A microscopic mechanism for arrest or continual replenishment remains open.

No Einstein equation, entropy balance, G or fitted area term entered. The construction has no matter feedback or physical clock. It establishes neither uniform vacuum cancellation nor Jacobson stationarity. Prior verdicts stand. PI closure remains open.
