# EX-GC88 plan — does the fermion's stiffness depend on where the Wilson term's weight sits?

2026-12-03 | EXPLORATORY | Claude | PI go-ahead 2026-12-03 02:23 UTC ("go ahead with the plan the review suggested and run"). Codex 87 review, priority. Frozen before any run. Our construction; not LaViolette's Model G and not Chain Theory.

## Question

87's fermion stiffness used one hand-chosen site weight for the Wilson on-site term. Codex: compare it with a link-based weight that gives the same uniform dispersion but differs exactly where the stiffness is measured. If the sign survives, the attraction is robust to this choice; if not, the microscopic placement decides it.

## Two prescriptions (frozen)

Everything else as 87 (Wilson–Dirac, r = 1, links N_xN_y, mass N_x, filled sea, LNO with the same uniform ε_f(N), scalar comparator K_s frozen in 87).
- **A (87):** Wilson on-site term β · 3r · N_x².
- **B (link-based):** Wilson on-site term β · (r/2) · Σ over the six neighbours y of N_x N_y.

Both give β·3rN² for uniform N, hence the same dispersion and the same subtraction ε_f. For an axial modulation they differ only in the x-direction on-site part (A: r N_x²; B: (r/2) N_x (N_{x+1} + N_{x−1})).

## Readouts

- Π_f,ren(j) for every axial mode j = 1..L/2 at L = 16, 24, 32; m = 0, 0.2, 0.5; both prescriptions. Route 1 (primary): 87's block diagonalisation with ε = 0.01, 0.02 and Richardson. Route 2 (check): exact second-order perturbation per transverse block in the flat band basis (H is quadratic in ε, so A1 and A2 are exact), no finite amplitudes.
- K_f by 87's three estimators (three-mode fit, lowest-mode slope, fit through zero) at L = 24 and 32; K_tot = 3K_s + K_f with 87's interval rule, the comparator error now divided by k̂² (Codex).
- **Doubler share (reading).** From route 2, Π_f,ren at the lowest mode split by the internal momentum p of the band states, binned by the number of components with |p_i| > π/2 (0 = the physical corner, 1–3 = doubler corners); pair terms split half to each state; the uniform subtraction binned by p the same way.

## Predictions and frozen interpretation

| | Quantity | Prediction | Role |
|---|---|---|---|
| G1 | uniform-N spectrum, prescription B vs the formula | 1e-12 | the two prescriptions share the dispersion |
| G2 | prescription A reproduces 87's K_f (L = 32) | 1e-8 relative | same code path |
| G3 | route 1 vs route 2, Π_f,ren at j = 1–4, both prescriptions, L = 16 | 1e-7 absolute | numerical check |
| G4 | LNO remnant a/\|ε_f″\|, B, L = 32 | ≤ 1e-4 | B is also local |
| **G5** | **sign and size of K_f^B; classification of 3K_s + K_f^B** | **reported** | **the question** |

**Interpretation (frozen):**
- K_tot positive for both prescriptions and |K_f^B/K_f^A − 1| ≤ 0.2: the attraction and its rough strength are robust to this choice.
- Both positive but differing by more than 20%: the attraction is robust, its strength is regulator-dependent.
- K_tot^B negative: the sign is decided by the microscopic placement of the Wilson weight, which is not derived; the 87 conclusion then holds only for prescription A.
- Interval spans zero: unresolved.
- Massless B has no trace-norm bound (H is not D H₀ D), so its sign is open too.

## Checks

- C1 flat spectrum, both prescriptions: 1e-12.
- C2 B in full 3D real space (L = 8) vs the block route for the axial j = 1 mode: 1e-7 absolute.
- C3 every mode, both prescriptions: Π_f,ren ≥ 0 reported (a negative short-wave mode is flagged, not scored).

## Budget

About twice 87 (0.11 core-h) plus the perturbation route: under 0.5 core-h, cloud. Cap: 2 core-h default.

## Limits

Two placements out of many; free fields; static N; one loop; LNO assumed.
