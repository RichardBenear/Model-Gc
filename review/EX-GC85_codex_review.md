# Independent review of GC85 — what the scalar vacuum supplies

**Verdict.** Accept the positive static gradient stiffness for the specified counted scalar. Once the firing rate N is allowed to vary, zero-point fluctuations make a spatial variation cost energy. The sign is the one required for attraction between like positive lapse charges. The unmodified vacuum also has a uniform slope and positive curvature at N = 1. It supplies neither equilibrium there nor a long-range Newtonian field. GC85 derives a term that earlier simulations supplied by hand. A microscopic principle selecting the vacuum subtraction, the physical degrees of freedom of N and their dynamics remain open. [Frozen plan](../spec/EX-GC85_plan.md) · [Results](../results/EX-GC85/EX-GC85_note.md)

## Independent calculation

I refitted the saved polarization values and derived a separate massless calculation that needs neither finite differences in amplitude nor an eigensolver. Write S as the positive square root of the flat negative lattice Laplacian, D as the diagonal matrix of site values N², and V as the number of sites. At zero scalar mass the mode matrix is D S² D. Hence twice the exact zero-point energy is the sum of the singular values of S D. That sum is at least the real trace of S D. Translation symmetry makes the diagonal entries of S identical, so the trace bound gives

$$
E_{\rm vac}[N] \ge e\sum_x N_x^2 .
$$

Here e is the flat zero-point energy per site. Uniform N saturates the bound. Subtracting this particular local function leaves a nonnegative energy for an arbitrary static profile. The inequality explains the observed sign and identifies a possible subtraction exactly for this species. The inequality itself gives no physical reason for the substrate to make that subtraction.

For a nonzero Fourier perturbation, let w(p) be the flat frequency, the square root of the sum of the three lattice quantities 4 sin²(p_i/2). Expanding the singular-value sum to second order in amplitude gives

$$
\Pi(k)-2e = \frac{1}{V}\sum_p
\frac{[w(p+k)-w(p)]^2}{w(p+k)+w(p)} .
$$

One way to obtain this is to expand D as 1 + 2εC + ε²C² for a diagonal cosine C. The C² trace supplies 2e in the normalized Hessian. The second variation of the singular-value sum pairs the matrix elements of SC and CS. In the flat momentum basis their difference supplies the frequency difference, while the curvature denominator is the sum of the two frequencies. The exact massless zero mode can be handled by continuity. Each summand has a definite sign. This also allows a check for wavevectors off a lattice axis.

| Sites per side | Massless K from this sum, using the registered three-mode fit | Lowest axial mode slope | Lowest face-diagonal mode slope |
|---:|---:|---:|---:|
| 16 | 0.028222 | 0.029167 | 0.028467 |
| 24 | 0.028457 | 0.028873 | 0.028530 |
| 32 | 0.028556 | 0.028785 | 0.028579 |
| 48 | 0.028635 | 0.028732 | 0.028632 |
| 64 | 0.028665 | 0.028717 | 0.028657 |

The last two columns divide the exact excess by the full lattice squared wavevector. They use different wavevector magnitudes, so their difference includes finite-wavelength effects. The last two sizes and all diagonal values are review diagnostics. Across the 12 published massless nonuniform modes the largest absolute discrepancy in Π between the sum and the saved calculation was 1.51 × 10⁻⁷. For the massive case I refitted the saved data only, obtaining K = 0.026600 at L = 32. [Saved measurements](../results/EX-GC85/EX-GC85_results.json) · [Experiment source](../src/exgc85.py)

## Scoring and qualifications

- **P1 and P2** reproduce the exact uniform massless scaling. They check the normalization, including the disclosed factor-of-two correction. **P3** was an open sign measurement. **P4** passes for both masses as registered. **P5** passes for the defined ratio √(K/Π(0)), which is 0.1094 sites in the massless case. This is a ratio of long-wavelength expansion coefficients. Interpreting it as a measured decay length far below one lattice spacing extrapolates the expansion outside its domain. The firm conclusion is that the unsubtracted static propagator has finite response at zero momentum and lacks a Newtonian pole. A spatial decay profile requires the full kernel.
- The plan gives 1/(8πK) for the induced coupling, while the results give 1/(4πK). The latter follows from the registered energy normalization, ½K times the squared gradient, and a matter term +q δN. After removing the uniform terms this gives K∇²δN = q and δN = −Q/(4πKr) in an infinite three-dimensional continuum at long distances. Thus 2.79 at L = 32 is a **conditional lattice-unit coefficient**. The run neither measured an interbody force nor varied the physical cutoff h. The change of coefficient between plan and report deserves an explicit correction.
- The small-volume massless full-matrix cross-check C2 misses its tolerance at L = 8. The exact response above independently protects the sign and scale. C1 in the code checks the one-dimensional Laplacian eigenvalues, whereas the plan describes a check of the three-dimensional flat frequencies. C4 is an excellent separate massive check at one mode. Three fitted coefficients through three modes interpolate exactly, so the fit residual itself carries little weight. The independently evaluated larger boxes provide a stronger check.
- For the massless species, the uniform slope and curvature are two conditions on a generic added potential, but one coefficient multiplying −N² cancels both because the whole uniform dependence is known. If the counterterm is **added** to the energy, its derivatives must be −A and −Π(0). The positive derivatives in the note apply to a function that is **subtracted**. The massive case has a different uniform dependence. A prescription chosen separately after inspecting each species would leave the mechanism unexplained. Likewise, a fermionic lattice Hamiltonian has its own spectrum, vertices and regulator, so the net stiffness of the project's matter content requires a calculation.

## Priorities for the next experiment

1. **Test the vacuum subtraction as a physical hypothesis.** Specify a single substrate or vacuum-reference rule before examining another dispersion or matter species. Predict the uniform slope, curvature and surviving gradient term. Check whether it keeps the positive energy of a real excitation as a source. Uniform shifts of N should reveal immediately whether the mechanism succeeds. Simply defining the counterterm to remove the measured uniform energy would reproduce the desired answer by construction.
2. **Demonstrate the spatial response with the whole kernel.** On a periodic box use a smooth localized positive source with a compensating uniform background and fix the mean of δN. Compare the unsubtracted and uniformly subtracted kernels. Register the sign, radial range and amplitude against the periodic lattice Green function at distances larger than the source and smaller than the box. A second weak probe would connect this calculation to a force observable. This is the cheapest bridge from stiffness to a gravity-like interaction.
3. **Then test dynamics and matter content.** Choose whether N is an independent propagating field or a constraint in a larger geometry. For a propagating proposal, calculate the low-frequency response and its sign as well as the static spatial coefficient before claiming a wave speed. Repeat with the project's counted fermion coupling and the same vacuum prescription. A static scalar functional alone supplies neither the time response nor the tensor and shift sectors needed for GR.
