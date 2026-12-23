# EX-GC174U — Smooth internal transport and vacuum-selected registry

2026-12-23 · EXPLORATORY · Design, analysis and controls: ChatGPT/Codex · Desk complete; PI closure pending. 
[Plan](../../spec/EX-GC174U_plan.md) committed before the controls at d76ddd0; [source](../../src/exgc174u.py), [record](EX-GC174U_desk.json).

**Conclusion:** Literal facet-rank matching is not a generally smooth, stress-free microscopic interaction if the five oscillating elements have persistent physical vertex identities. An alternative is promising: let the relative internal permutation between neighboring cells be a degree of freedom, without attaching an independent facet-shape energy to it. For the positive harmonic bosonic mismatch on any finite connected graph with positive scalar weights and inertia, the bosons' own zero-point energy is strictly minimized by trivial loop transport. This is an exact analytical result, supported by tiny controls; no bare loop penalty or fitted transport parameter. A flat registry can persist through a facet crossover and introduces zero *additional* static vacuum energy relative to the trivial scalar connection for any geometry within this operator class. The physical availability and evolution of the registry, total fermion-plus-boson vacuum selection, absolute vacuum stress and the full GC174C Wilson strain remain unresolved. Do not claim a successful gravity or mass mechanism.

## 1. What is already known

See prior-art search in the plan. GC174B/T show the four local simplex-volume coordinates and nontrivial shared-face permutation transport. GC174C matches the squared flat GC171 Wilson symbol conditionally. GC164 and GC170-D0 already show a different vacuum-driven **fermion ring twist** preference for pi; GC172 shows a wrong-sign gravitational response when a basic boson tower is added. This investigation is about the external intercell connection of the four internal scalar components, not redoing the internal ring or bulk uniform-shear tests. GC128 proper event weighting, GC137 random-substrate suppression of extensive shear (with PV), GC141 coordinate relabelling, and GC163A's Poisson shape memory controls delimit rather than establish physical dynamics.

## 2. Issue one: literal ranking runs into a crossover

Use two adjacent facet fractions a-s and a+s in one cell, b-d and b+d in the next (d>0), other ranks held away. Let h(x)=x²/2+x⁴/8, units kappa ell² suppressed. By GC174T the optimized contribution for these two is

    C(s) = h(a-b+|s|-d) + h(a-b-|s|+d).

It is continuous, but its derivative has a jump at zero:
 
    C'(0+) = h'(a-b-d)-h'(a-b+d) < 0,
    C'(0-) = -C'(0+).

Thus a generic tie is a cusp at the crossing, not a smoothly selected physical partner. If q denotes deviations of volumes attached to real vertices, the transport flips the labels of two independent components. A continuous q cannot in general also keep fixed the sorted q coordinates. For a generic neighbor, its mismatch energy changes in a finite step under an instantaneous rank swap. In an isolated control with equal physical vectors on both sides before the swap, the post-swap difference is nonzero for q_i != q_j. If we instead reset the two physical components to keep the rank-coordinate vector continuous, there is a jump of squared length 2(q_i-q_j)² in the persistent vertex coordinates. A positive nearest-tick kinetic action contains this divided by the elapsed time (or twice that time depending on kinetic convention), divergent in the smooth limit at a fixed finite q. Dynamics can avoid this only by changing the model, e.g. q_i=q_j at crossing, swapping physical elements with a real finite-time interaction, or ceasing to distinguish their identity.

The exchange has determinant -1 in the four-dimensional sum-zero metric. A norm-preserving continuous path in O(4) from identity to that exchange does not exist: determinant is continuously fixed to ±1. The simplest equally weighted interpolation (I+P)/2 kills the antisymmetric component; thus smoothing by mixing these permutations cannot preserve the four-mode norm at the tie. This is not a no-go for all possible additional fields or enlarged spaces; it rules out this exact orthogonal interpolation without new structure.

Example valid normalized fraction vectors f=(.12-s,.12+s,.20,.25,.31), g=(.08,.16,.20,.25,.31), illustration of the algebra rather than a sampled pair of simplices. At s=0 the minimized energy is .00160064. Derivatives are +.080064 and -.080064. Finite-difference at step 1e-7 agrees to 1.01e-7. With q=(.03,-.03,.01,-.01,0) and the same neighbor q, the swap gives edge mismatch cost .00360324 from zero, or squared physical reset .0072. Averaged rank map singular values (1,1,1,~1e-16). Units illustrative, not measured vacuum energy.

**Gauge versus motion.** If the labels are just conventions, transform q and all its associated geometric descriptors and couplings together. Write R_s(t) for a local-to-registry bijection and P_st=R_t^-1 R_s for transport. A temporal link from tick k to k+1 can be T_s=R_s(k+1)^-1 R_s(k). The norm of q(k+1)-T_s q(k) becomes the norm of the difference of registry coordinates; space-time loop products telescope if both temporal and spatial links use those registries. A sudden *change of coordinate chart* costs no physical energy. It is not the same as silently exchanging physical child volumes while holding their vertex descriptors fixed. At equal facet fractions a rank based chart is ambiguous; no mathematical need to assign physical identity by rank. A persistent independent registry could simply keep its transport unchanged through a geometric rank crossover. Actual local updates or spacetime histories are not specified; simultaneous rank-chart changes are gauge bookkeeping, not a nonlocal instantaneous signal or a law of motion.

## 3. Issue two: the literal matching energy gravitates unless a symmetry controls it

If C(P) of GC174T is physically added to the action to select P, the minimized C is generically nonzero and shape dependent. Its force must be included. Replacing f by f+q in the full mismatched pair potential gives the expansion

    h(d+x) = h(d) + h'(d)x + (1/2)h''(d)x² + ...,
    h'(d)=d+d³/2, h''(d)=1+3d²/2.

At different neighbor facets, the constant, forces and nonuniform stiffness all survive. In the example at s=.005 the five-component gradient norm is .0495278 (sum-zero in this symmetric example). Subtracting the background or the linear term by hand is not a derivation. It would also not generally restore the GC174C spectrum.

Homogeneous Poisson points at fixed proper density on unbounded flat Euclidean space are invariant in distribution under volume-preserving linear maps followed by intrinsic Delaunay reconstruction (not a frozen graph pushed forward). Any finite-mean local intrinsic extensive mark such as a matching cost has the same bulk mean density under that sampling symmetry. This is a possible protection against a *mean uniform shear* term, consistent with GC128/133/137 and GC163A; it is not protection for individual frozen cells, boundary terms, density changes, physical dynamics, or curvature. It is not a new simulation. For fixed connectivity a shape cost can have nonzero strain derivatives. The normalized f_i do not change under an isotropic scaling, but this does not eliminate a vacuum volume term: with proper counts/events at fixed density the number of contributions grows with proper volume, and their weights may depend on scale. A nonzero mean cost per event gives an extensive constant; its metric variation needs the full physical action. No claim of a cosmological constant calculated here.

## 4. A third way: let the oscillations select their own transport

**Hypothesis:** five internal slots per simplex (q sum zero) and a relative permutation of these slots per link are permitted to vary independently of facet size and fixed shared vertex identity. This is an additional candidate microscopic degree of freedom. The relative permutations may represent how subelements connect rather than requiring their vertices to coincide. We do not put in a separate matching energy or a flat-loop constraint. Use only the quadratic part of the existing positive mismatch potential, with a positive scalar link weight w_uv and positive scalar inertial measure m_u (proper counting to be derived for the physical model). Let rho(P) be the orthogonal four-dimensional sum-zero representation.

    U_2(q,P) = 1/2 sum_{u~v} w_uv ||q_v-rho(P_uv) q_u||².
    H_P = M^(-1/2) L_P M^(-1/2),   M = diag(m_u I_4).
    E_b(P) = (1/2) Tr sqrt(H_P)  (hbar=1).

All P give U_2(0,P)=0. Classical vacuum q=0 alone does not choose a P. The harmonic quantum zero-point reference can. This is a conditional quantization/adiabatic energy assumption, not a derivation of time or quantization from a Euclidean 4-simplex construction.

**Proof.** Let H_0 be the same operator with identity on every link. The diagonal of H_P is scalar and identical for all P; off-diagonals are -a_uv rho(P_uv)^T or -a_uv rho(P_uv) with a_uv=w_uv/sqrt(m_u m_v)>0. Pick c at least the largest scalar diagonal, so K_P=cI-H_P has nonnegative scalar diagonal and positive scalar coefficients multiplying orthogonal link matrices. Every term of Tr K_P^j is a nonnegative closed-walk weight times the trace of its internal loop product. For any permutation P in S5, Tr rho(P)=number of fixed labels minus 1 <=4; equality iff P is identity. Thus Tr K_P^j <= Tr K_0^j term by term. At least one strict inequality occurs if any closed walk of positive weights has nonidentity holonomy. Expanding exp(tK) and multiplying by exp(-ct) gives

    Tr exp(-t H_P) <= Tr exp(-t H_0)  for all t>0,

strict for any nontrivial loop transporter. Use the scalar identity sqrt(x)=(1/(2 sqrt(pi))) integral_0^infty (1-exp(-t x)) t^(-3/2) dt (x>=0), applied to finite nonnegative spectra:

    E_b(P)-E_b(0) =
      (1/(4 sqrt(pi))) integral_0^infty
      [Tr exp(-t H_0)-Tr exp(-t H_P)] t^(-3/2) dt >= 0.

Strictly positive for any nontrivial holonomy. A flat P can be transformed to identity by parallel registry choices on a spanning tree, so all eigenvalues equal those of four copies of the scalar H. This includes arbitrary positive weights/inertia and fixed finite graph topology; for nontrivial global cycle sectors the unrestricted global ground state is the trivial-holonomy sector, while a sector externally constrained to nontrivial holonomy need not access it. For the four zero modes the finite-graph massless oscillator energy is the infimum/limit of positive frequency, not a normalizable free-coordinate ground state unless zero modes are fixed or otherwise treated. The integral is finite without a heavy regulator. Common positive diagonal additions preserve the trace argument; a shifted determinant has the same strict sign by the analogous log integral, but the unshifted zero-mode log determinant is singular.

**Consequences conditional on the model:**
- Static minimization of the *existing positive* bosonic harmonic energy prefers all loops to return the same four-mode vector. This is global energy minimization, not an independent imposed loop energy, no facet ranking or transport parameter.
- A flat registry can be carried through smoothly changing geometry with no reassignment at facet ties. If the local representation chart changes, the temporal gauge link above makes it purely bookkeeping.
- E_b(flat,g)-E_b(identity,g)=0 exactly for every geometry g within this operator class. Hence no extra stress from selecting a flat transport relative to that physical scalar reference, even when edge weights and proper inertia vary. This is not setting E_b itself to zero and does not remove the ordinary vacuum density, scalar shape response, curvature response, or defect/link fluctuations. If the ground-state sector changes under actual graph surgery or constraints the conclusion needs a new argument.

## 5. Numerical desk controls

All four implemented checks passed. Unit weights on triangles/cycles (dimensionless frequency units), arbitrary positive heterogeneous weighted six-node graph, random Euclidean 4D Delaunay dual graphs with 12/18 points (39/107 cells). For Delaunay controls choose positive link weight proportional to shared proper 3-area / centroid distance and inertia proportional to parent 4-volume, each normalized by its median for conditioning. These are illustrative, not derived GC128 coefficients and not physical spacetime time slicing. No boundary periodicity or bulk extrapolation. Enumerate all 120 closing-link permutations on one triangle; cycle comparisons use exact trigonometric spectrum; arbitrary flat registry and single nonbridge link transposition controls. Zero eigenvalues clipped only within 1e-11 of spectral scale; expected null counts from GC174T group enumeration match. Positive determinant shift = largest diagonal only as algebraic diagnostic, not a regulator field. Raw spectra summaries/heat trace checks in JSON.

| Triangle loop cycle type | Number | Uniform modes | Excess boson energy |
|---|---:|---:|---:|
| identity | 1 | 4 | 0 |
| transposition | 10 | 3 | .267949 |
| two transpositions | 15 | 2 | .535898 |
| 3-cycle | 20 | 2 | .475129 |
| 3-cycle + transposition | 20 | 1 | .743079 |
| 4-cycle | 30 | 1 | .667551 |
| 5-cycle | 24 | 0 | .854110 |

One transposition in rings of length 3,5,9 costs .267949, .158384, .0874887; direct spectra match periodic plus antiperiodic analytic result to 5.33e-15. *Not* a physical particle mass or a thermodynamic defect tension.

| Graph | Base energy | One twisted link: excess | Shared-face excess | Random link excess | Flat rank or registry excess |
|---|---:|---:|---:|---:|---:|
| 6 nodes, 9 edges | 20.4222 | .182543 | not applicable | .914221 | 0 to tolerance |
| 12 points, 39 cells, 81 edges | 168.959 | .0892779 | .687311 | 1.27881 | 0 to tolerance |
| 18 points, 107 cells, 240 edges | 518.705 | .0447159 | 1.53987 | 2.79085 | 0 to tolerance |

Trivial connections have 4 exact uniform modes, one transposition has 3, random and these two shared-face samples have S5 holonomy and 0. Positive heat trace gaps hold to tolerance, including heterogeneous weights/inertia. The proof, not the sample count, establishes the universal bound for this operator class. Differences across graphs are not a scale law; the median-normalized coefficients differ. No production timing, graviton mass, signed multiplet energy or binding measured.

## 6. Limits and what to do next

**Critical compatibility test:** GC174C's full Wilson-matched scalar squared operator is not generically a positive connection Laplacian plus diagonal on a random graph. Even on a regular grid W² has positive off-diagonal coefficients for two-axis displacements, from 2W_x W_y; the positive closed-walk expansion of cI-H is therefore not guaranteed. The 1D r=1 identity sin²p+(1-cos p)²=2(1-cos p) does put that spatial block in the positive graph form, and each independent untwisted internal ring Fourier block can add a nonnegative weighted external Laplacian and scalar diagonal if the mixed strain remains in that form. In multiple dimensions and with noncommuting transported shifts we have no such general guarantee. Do **not** insert the simpler Laplacian in place of the matched Wilson operator and assume cancellation or correct gravity.

There is a more fundamental tension: if the fermion squared determinant is exactly the same operator (same weights, P and multiplicities, equal twists) with opposite sign, its contribution cancels the bosonic preference exactly. The numerical same-spectrum signed diagnostic is an algebraic cancellation identity, not independent evidence of a physical fermion action. GC174C's opposite-twist finite determinants are not identical, and GC171 true spinor transport is not automatically the registry permutation. The actual signed vacuum may reinforce, cancel or oppose the boson-only preference. A defect can have positive bosonic energy while the total vacuum prefers it. Neither link-update dynamics nor microscopic origin of the permissible registry changes has been derived. Integrating over discrete links rather than minimizing them could introduce entropy, fluctuations and new metric-dependent terms. Do not assume global equilibrium is dynamically attained or a unique microscopic state.

**Decision:** Set aside literal energetic facet rank selection as a universal smooth stress-free mechanism; keep rank as a useful coordinate chart/control only. Prefer vacuum-selected independent internal registry as a concrete conditional hypothesis. Next do a small analytical common-strain compatibility check: place genuine scalar registry transport into the same external/internal microscopic difference construction as the GC171 spinor; identify which connection the fermion actually sees, derive the total signed preference with the existing mode count and no added regulators, and test whether four uniform null modes, shared strain, gap/curvature and proper-time energy can coexist. For a link dynamics model, require local reversible updates or a conservative action including transport energy and tie handling, rather than instant global optimization. Hold D/E and breather production until those conditions are met. No re-testing the old uniform-shear baseline and no tuned flat subtraction.

Compute: one process, one numerical thread, 0.15625 CPU seconds (0.0000434 core-hours), Windows 11, Python 3.13.2, NumPy 2.2.4, SciPy 1.16.1; below 0.02 core-hour own stop. Run `python src/exgc174u.py results/EX-GC174/EX-GC174U_desk.json` from repo root. Source imports geometry and permutation helpers from prior `src/exgc174t.py`. No criteria changed after output; the one initial catalog search printed a Windows character encoding error and was repeated with UTF-8 before the plan/controls. PI closure pending.
