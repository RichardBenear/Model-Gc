# Independent review of EX-GC106

Reviewed [4cb0644](https://github.com/RichardBenear/Model-Gc/commit/4cb0644ec0196dc06fc5ff36c6c64fcedffbd8ee), including the [plan](../spec/EX-GC106_plan.md), [engine](../src/exgc106.py), [scorer](../src/exgc106_score.py), [raw records](../results/EX-GC106/records), and [archived real-space cross-check](../results/EX-GC106/EX-GC106_recompute.json). I independently refit the archived results and ran a new off-grid calculation with the repository engine. The refits check the analysis of the recorded data. The off-grid calculation tests momentum-window sensitivity using the same implementation.

**Verdict.** GC106 establishes clean subthreshold poles for the tested tensor channels in the continuous-time Whitney model. The 4D Whitney response has positive tensor coefficients in the sampled directions and still misses a common light cone. The new small-momentum $[111]$ check gives a Euclidean stiffness ratio corresponding to a speed of about $0.743$ in photon units. Lorentzian propagation and the full gravitational constraints remain open. The follow-up that varies the metric within each cell is documented separately. [Published GC106 results](../results/EX-GC106/EX-GC106_note.md) · [Varying-metric pilot](../results/EX-GC106/varying_metric_pilot_note.md)

## Part A — GC105's fitted slopes correspond to poles at small momentum

GC105's lowest available poles were close to the pair threshold. GC106 sampled $q=0.01,0.02,0.03,0.04$ on independent internal momentum grids. Across the 18 archived direction, polarization, mass, and grid combinations, the extrapolated pole slopes run from 2.2248 to 4.9186 in units of the flat massless Dirac–Kähler speed. I refit $\Pi(q)-\Pi(0)$ to $Kq^2+Qq^4$ and extrapolated $\omega/q$ linearly in $q^2$. The pole slopes agree with $\sqrt{K/\kappa(0)}$ to $7.9\times10^{-6}$ relative. At every sampled momentum the pole frequency is below 48% of the first coupled gap, and $Z\kappa(0)$ lies between 0.9895 and 0.9999. The archived poles therefore have substantial tensor weight in each tested channel.

The subtracted static curvature is positive at every sampled momentum. For $\omega=i\gamma$, the pair contribution to the subtracted inverse kernel is nonnegative because every transition weight is nonnegative. The imaginary-axis kernel stays positive, ruling out the GC104-type growing root at those momenta within this response model. The spread in the slopes establishes directional and polarization dependence relative to the massless Dirac–Kähler cone. A causal front speed is a separate observable. [Response implementation](../src/exgc106.py) · [GC105 review](EX-GC105_codex_review.md)

## Part B — the body-diagonal mismatch survives a much smaller momentum window

The published 4D fit gives ratios of approximately 0.55 and 0.89 along $[110]$ and 0.75 along $[111]$. The fitted temporal and spatial matrices are positive in these tested tensor subspaces. Along $[100]$, the time–axis exchange forces the ratio to one even though the two polarizations' stiffnesses differ by about a factor of three. [Scored matrices](../results/EX-GC106/EX-GC106_results.json)

I ran the $m=0.5$, $[111]$ cross tensor at matched temporal and spatial external momentum magnitudes. For the spatial response I used $q\,(1,1,1,0)/\sqrt{3}$, and for the temporal response I used $q\,(0,0,0,1)$. I evaluated $[\Pi_E(q)-\Pi_E(0)]/q^2$ on each and took the square root of the spatial-to-temporal ratio. The published smallest spatial momentum at $L=16$ is about 0.680. This check uses external momenta of 0.02 and 0.04, with the internal grid varied independently.

| Internal grid | External momentum | Spatial secant | Temporal secant | Square root of stiffness ratio |
|---:|---:|---:|---:|---:|
| $12^4$ | 0.02 | 0.099325 | 0.180226 | 0.74237 |
| $12^4$ | 0.04 | 0.099319 | 0.180179 | 0.74245 |
| $16^4$ | 0.02 | 0.099395 | 0.180269 | 0.74254 |
| $16^4$ | 0.04 | 0.099388 | 0.180221 | 0.74262 |

The near-constant ratio supports a leading $q^2$ mismatch in this channel, beyond agreement between fits to the original box modes. Both tested cubic Hodge rules give anisotropy and the choice changes its magnitude. A different cubic construction could still satisfy the light-cone condition.

I also recover the axial $2K_T/K_N$ ratios at $L=16$. The plus values are 0.11189 and 0.11128 at the two masses, against the benchmark of 0.25. The cross values are 0.03733 and 0.03666. The similar plus ratio under the two tested Hodge rules is a result about those prescriptions. [GC106 normalization](../spec/EX-GC106_plan.md)

## Diagnostic proposed in the review

Assemble the ten-component metric Hessian $H(q)$, including $h_{00}$ and $h_{0i}$, with the same Hodge operator. Let $G(q)$ map a gauge displacement to the discrete symmetric gradient. Test $H(q)G(q)$ directly, since testing only $G^\dagger H G$ can miss mixing between gauge and physical directions. Normalize the gauge perturbation to unit strain so its extra power of momentum does not hide a leading residual. Include axial, body-diagonal, and mixed time–space momenta.

Establish flat-background stationarity and specify the full-metric subtraction before interpreting the Hessian. At $m=0.5$ and $L=16$, the raw axial uniform curvatures are about $-1.458$ for plus and $-0.404$ for cross in the normalized basis. Report the raw and subtracted responses. This check can locate gauge breaking and test whether constraint reduction changes the inferred cone. It does not change the coefficients by itself. The later varying-metric pilot tests an actual change to the matter–metric coupling while continuing to induce the metric response. [Linear Y1 control](../results/EX-GC34N/EX-GC34N_note.md) · [Varying-metric pilot](../results/EX-GC106/varying_metric_pilot_note.md)
