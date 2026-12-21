# EX-GC159-P10 — Do local probes see the same geometry?

2026-12-20 · CVM · EXPLORATORY · ChatGPT / Codex · 0 simulation core-hours

[P9 profiles](../P9/README.md) · [P7 operators](../P7/README.md) · [Arithmetic](probes.js) · [All 20 cases](probes.csv) · [Log](../../../archive/explore_LOG_to_2026-12-21.md)

**Conditional agreement.** At the P9 pause, a localized transverse measurement on the full pattern approaches a common metric as scale separation grows. At the original 16-to-1 separation the finite probe discrepancy is substantial. Almost all of it is present on the smooth reference alone. The discrepancy has an exact interpretation as signal outside the selected spinor packet. This screen measures projected responses. It cannot establish identical propagation of freely evolving packets.

## 1. What was measured

Use P9's balanced square wave of period N and amplitude log 2 plus a cosine of period P and the same amplitude. Compute the first minimum of the P9 loss diagnostic on the **combined** pattern. At that same instant write the full log strength as h and its surviving cosine as s. The reference retains s without the square wave. No second stopping time is chosen. The rule still requires external arrest.

Prepare an identical normalized real layer envelope f for both probes, with transverse plane wave momentum k in x or y. The intensity $p_z=|f_z|^2$ is a wrapped Gaussian centred on each integer layer, with standard deviation w before wrapping, truncated at nine standard deviations. Use w = N/2, N and 2N. The flat control weights all 2N+1 layers from −N through N equally. Denote averaging with p by brackets and set $T=e^{h}$ for x or $e^{-h}$ for y.

* Scalar. Subtract the expectation of the zero-transverse-momentum operator on the same packet. The exact increment is $4\sin^2(k/2)\langle T^2\rangle$.
* Spinor. Take the odd part under k reversal of the P7 Wilson operator and project back onto f. The z operator and even Wilson term cancel, leaving $i\gamma_a\sin k\langle T\rangle$. Square the amplitude after projection.

The leading transverse coefficients are therefore $Q_s=\langle T^2\rangle$ and $Q_f=\langle T\rangle^2$. Both give one in the uniform w reference direction (fourth axis, distinct from packet width). With the unchanged unit z and fourth links as calibration, quote the transverse volume proxy $v=1/\sqrt{Q_x Q_y}$. The z coefficient is assumed from the substrate, not measured by a localized z dispersion fit. Every event still counts once.

**Important distinction.** With $\Pi=|f\rangle\langle f|$,

$$
Q_s-Q_f=\|(1-\Pi)Tf\|^2=\mathrm{Var}_p(T).
$$

If all outgoing layer components of the odd spinor response are collected, its squared norm gives $Q_s$ exactly. A same-envelope measurement misses the orthogonal part even on a smoothly varying geometry. The finite gap alone cannot diagnose two physical metrics. This is a matrix-element test, not a low-eigenvalue calculation on an isolated patch or a real-time scattering experiment.

## 2. Full pattern compared with the smooth reference

Worst percentages over all centres and applicable axes or species, computed separately per column. Gap is $100(Q_s/Q_f-1)$, texture error is $100|Q(h)/Q(s)-1|$, volume error is $100|v(h)-1|$, and centre error compares Q(h) with $e^{\pm2s(z_0)}$ at the packet centre. No fitted constants or pass threshold. Each row below uses w = N.

| N | P | P/N | Mixed gap | Smooth gap | Texture error | Volume error | Centre error |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 32 | 4 | 17.358% | 17.120% | 0.3881% | 26.655% | 207.91% |
| 8 | 128 | 16 | 6.371% | 6.357% | 0.0262% | 11.520% | 16.57% |
| 32 | 512 | 16 | 6.381% | 6.368% | 0.0251% | 11.536% | 16.60% |
| 8 | 512 | 64 | 0.459% | 0.458% | 0.00121% | 0.912% | 1.047% |
| 8 | 2048 | 256 | 0.02895% | 0.02892% | 0.00006% | 0.0579% | 0.0655% |

Scaling both lengths together does little. Increasing their ratio at fixed N helps. At 4-to-1 the packet spans much of the wave and the centre is a poor description. Maxima in different columns need not occur at the same centre. The texture error uses paired differences directly.

| Probe | Gap at 8/128 | Gap at 8/512 | Gap at 8/2048 |
|---|---:|---:|---:|
| Gaussian N/2 | 1.763% | 0.116% | 0.0073% |
| Gaussian N | 6.371% | 0.459% | 0.0290% |
| Gaussian 2N | 17.704% | 1.794% | 0.1156% |
| Flat 2N+1 sites | 2.718% | 0.180% | 0.0112% |

Narrowing the probe reduces smooth variation within it but can increase sensitivity to texture. At 8/128 the N/2 Gaussian has 0.0556% texture error versus 0.0262% for N. Even a broad 2N Gaussian improves markedly with separation. None of these widths is selected by the vacuum.

## 3. Why a limiting window exists

For N=8 fixed and P growing, write $\ell=4\sin^2(\pi/P)$ and $m=2-\sqrt2$ for the slow and lowest fast rates. The pure square-wave derivative of D has just one simple zero (P9 two-frequency test with unequal turning-point and actual weight ratios). The slow contribution to the derivative tends uniformly to zero on bounded time intervals, including its first derivative. Thus the first minimum moves to infinity. At $t=\log(1/\ell)/m$ the fast derivative terms are $O(\ell^2\log(1/\ell))$ while the slow term is positive of order $\ell$. A minimum must have occurred by then for sufficiently large P. Hence $\ell t_*\to0$ while the fast residual goes to zero. The retained fraction of the slow curvature tends to one, although its absolute amplitude in step units decreases with increasing P.

For a packet centred at c the root mean square log deviation from s(c) is bounded by

$$
\|h-s(c)\|_{p,2}\le \|h-s\|_\infty + 2\pi(\log 2)\,\mathrm{rms}_p(z-c)/P
$$

using unwrapped offsets. The exponentials are Lipschitz on the bounded input range. Both coefficients therefore converge uniformly in c to the centre metric and v to one whenever the width divided by P tends to zero. One may take $w=\sqrt{NP}$ so the packet covers progressively more texture periods while remaining local. The finite tables use fixed multiples of N. This proof is for the specified family and clock. It gives no disordered-graph or general covariance result.

## 4. Reproduction and next decision

Run **node probes.js** for the closed-form sums. CSV errors are fractions, t is dimensionless, and box denotes the flat control. The script evaluates the same P9 root by bracketing and bisection, then uses both full profiles at every centre. A separate variance calculation using nearest periodic offsets reproduced the w=N gaps and volume errors at separations of 16 and above within $3\times10^{-15}$. No simulation or time evolution was run.

**Implication for matter feedback.** A source test is warranted in this limited sector. A first constraint follows already. Adding a steady source J to P9 gives $\dot u=-Lu+J$. On a periodic graph summing the equation requires zero total J for stationarity. A strictly positive localized energy density inserted directly would drive the mean indefinitely. A divergence of pair transfers sums to zero automatically, but its shape and sign must be derived from matter interactions. Test that law against a source-free control and a uniform matter state. Do not subtract the mean by hand. The present u describes reciprocal shear, so an isotropic source cannot simply be identified with a preferred x versus y direction.

No Einstein equation, entropy balance, G or area coefficient entered. The pause is conditional and the probes are Euclidean. No physical vacuum dynamics, entanglement stationarity or gravitational source law is established. Prior verdicts stand. Closure remains with the PI.
