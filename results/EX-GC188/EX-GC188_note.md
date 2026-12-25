# EX-GC188 — which quantity do phase-geometry exchange rules respond to, and does the patch heat up?

2026-12-25 | Claude | EXPLORATORY screen | PI go-ahead: "yes, go ahead" (Richard, 2026-12-25 15:20 UTC) |
cost under 0.01 core-h (registered run 44 s, post hoc 39 s, recompute 26 s; 2-core cloud container) |
**PI CLOSED on merge of PR #256** (unless Richard writes "it's open").

Our construction (CVM). The starting point is Codex's Phase-Geometry Exchange Rule (relayed by Richard,
2026-12-25), U = e^{-i lam F} e^{-i theta T} R. Plan and frozen forecasts: the `explore/LOG.md` row (commit 443e2507,
pushed before any code ran). Code: `src/exgc188.py` (run, posthoc), `src/exgc188_score.py`,
`src/exgc188_recompute.py`.

## Conclusion

1. **None of the four rules sees what gravity needs to see.** That means a mass at rest *and* uniform matter, while
   ignoring a constant vacuum energy.
   - **Codex's rule (R1)** does not depend on the mass at all. It responds to how much amplitude sits on the contact
     sites and to their relative phase, which is density and current.
   - **The difference rules (R2, and the counted rule R3)** see mass but are exactly blind to uniform matter.
   - **The absolute-energy rule (R4)** sees both, but it also responds to a constant added to the vacuum energy. It
     would only work if the vacuum energy were subtracted by hand, which is the cosmological-constant problem in
     miniature.
   - This was the main forecast (F5), and it held. The reason is structural. A flip that only moves a diagonal keeps
     the volume fixed, and it treats the four corners symmetrically. A symmetric (uniform) filling therefore gives no
     preferred diagonal. The homogeneous response has to come from a move that changes volume, or from a constraint.
     That is how GR handles it: in GC179, dust drives the Friedmann equation through the lapse constraint, not through
     dE/dV, which is zero for dust.
2. **The small patch heats up and forgets its geometry.** This only shows once a design flaw is removed.
   - The registered rings (pi twist) have degenerate internal modes. Half of each ring's single-particle states never
     touch the contact site (Krylov rank 2 of 4). These "dark" states are conserved, so the registered patch looks
     integrable: spacing ratio 0.36 (R1) and 0.41 (R3), against 0.39 for uncorrelated (Poisson) levels. Under R1 it
     also keeps a memory of its starting geometry (|<Z>| 0.41).
   - With a generic twist (0.8 pi, post hoc), every ring mode touches the contact site. Then both rules are chaotic
     (spacing ratio 0.57 and 0.51; random-matrix values are 0.53 to 0.60).
   - After 2000 sweeps the geometry is close to maximally mixed (link purity 0.27 and 0.29; the minimum possible is
     0.25), and the mean diagonal state is about zero.
   - This is the "graph lottery" that GC33A predicted for quantum link dynamics. Nothing in these rules prefers one
     geometry, so the circuit spreads over all of them.
3. **A side finding.** Under Codex's rule, a fermion in a dark ring mode would carry mass but exert no geometric
   response at all. Any rule that couples geometry to a contact amplitude, rather than to energy, has this blind spot.
4. **Reading.** The screen confirms the two worries raised in discussion with Codex, and adds a third.
   - A local flip has to respond to energy measured from the vacuum, which no rule here does without inserting it.
   - Reversible exchange alone heats.
   - Uniform matter cannot be seen by any volume-preserving move.

   All three point the same way as the earlier discussion: the response to matter has to be a *constraint* tied to the
   event rate (the lapse) and to the creation of volume, not a flip rate. The next step that follows from this is a
   rule with a number-changing move, where an element can be created or removed. Its rate would be set by the local
   tick count, and it would be tested on whether uniform matter changes the creation rate while a vacuum-energy shift
   does not.

## Set-up (as frozen)

- **Element.** A ring of 4 sites with spinless fermions: ring hop 1, pi twist, onsite m, and an optional
  nearest-neighbour ring interaction V. The contact is ring site 0.
- **Plaquette.** Elements A B C D with fixed outer edges and one link qubit (0 = diagonal AC, 1 = BD). T is the contact
  hop on the existing edges. R = exp(-i tau sum h_X), with tau 0.5 and theta 0.5. Each h_X carries a vacuum shift
  eps0 x identity.
- **The four rules.**
  - R1 (Codex): F = |1><0| d1^+ d0 + h.c.
  - R2 (difference): X (h_A + h_C - h_B - h_D).
  - R3 (counted): pure link tunnelling X, with each ring weighted by its degree/2.5. Matter biases the geometry
    through the energy difference between the two diagonals; nothing about energy is put into the flip.
  - R4 (absolute): X sum h_X.
- **S1 measures.** Flip propensity Gamma = ||G psi||^2, and branch bias Delta = <H_w(1) - H_w(0)> for R3, both on ring
  eigenstates at link 0. Masses: light m 2, heavy m 4 (rest energies 0.586 and 2.586). V -1, eps0 0.7.
- **S2.** A 2 x 3 patch (two plaquettes, two link qubits) with N = 0 and 2. One sweep is
  e^{-i lam F2} e^{-i lam F1} e^{-i theta T} R, with lam pi/4 and masses with 5% fixed-seed disorder. Measured: the
  spacing ratio, and averages over sweeps 1001 to 2000.

## S1 results (one plaquette)

| case | R1 Gamma | R2 Gamma | R3 Delta | R4 Gamma |
|---|---:|---:|---:|---:|
| vacuum | 0 | 0 | 0 | 0 |
| light at rest in A | 0.125 | 0.343 | -0.234 | 0.343 |
| heavy at rest in A | 0.125 | 6.686 | -1.034 | 6.686 |
| uniform, light | 0.1875 | 0 | 0 | 5.490 |
| uniform, heavy | 0.1875 | 0 | 0 | 106.98 |
| A + C, phase 0 / pi/2 / pi | 0.25 / 0.125 / 0 | 0.343 (all) | -0.234 (all) | 0.343 (all) |
| A + iB / A - iB | 0.0625 / 0.0625 | 0.343 / 0.343 | 0 / 0 | 0.343 / 0.343 |
| bound pair in A (E 0.628) | 0.25 | 0.394 | -0.251 | 0.394 |
| single at the same E | 0.125 | 0.394 | -0.251 | 0.394 |
| vacuum shift eps0 0.7 only | 0 | 0 | 0 | 7.84 |

- R2 and R4 respond to E squared, so they cannot tell the sign of the energy. R3 is linear in E.
- Under R3, positive energy at A biases the geometry *against* the diagonal that touches A. In the counted reading,
  matter lowers its own connectivity. Whether that reads as attraction depends on how connectivity maps to distance,
  which this patch cannot say.
- The bound pair and a single excitation of equal total energy give the same response under R2, R3 and R4. This holds
  by construction, because those rules use the full ring Hamiltonian. Under R1 they differ (0.25 against 0.125),
  because R1 counts fermions on contact sites.

## S2 results

| run | dim | spacing ratio | mean abs <Z> | link purity |
|---|---:|---:|---:|---:|
| R1, N 0 | 4 | — | 1 (frozen) | 1 |
| R3, N 0 | 4 | — | 0.000 | 1 |
| R1, N 2, pi twist (registered) | 1104 | 0.364 | 0.408 | 0.410 |
| R3, N 2, pi twist (registered) | 1104 | 0.406 | 0.002 | 0.359 |
| R1, N 2, 0.8 pi twist (post hoc) | 1104 | 0.567 | 0.027 | 0.267 |
| R3, N 2, 0.8 pi twist (post hoc) | 1104 | 0.511 | 0.011 | 0.291 |

- **The vacuum.** Under R1 the vacuum's geometry is frozen: with no fermions, nothing can flip a link. Under R3 the
  vacuum geometry tunnels freely.
- **Order dependence.** Swapping the order of the two plaquette events changes the sweep by 0.386 in operator norm
  under R1, and by 0 under R3, whose flips act on different qubits.
- **Unstable registered ratios.** The registered pi-twist spacing ratios have exactly degenerate levels, so their
  value moves in the third digit between runs and between paths: 0.362, 0.364 and 0.364 (recompute). The committed
  results file is the second run.

## Scoring (frozen forecasts)

| forecast | result |
|---|---|
| F1 R1 blind to mass (rest and uniform) | PASS (equal to 1e-16) |
| F2 R1 Gamma = (1 + cos phi)/8 | PASS |
| F3 R2, R3 see mass, blind to uniform fill and vacuum shift | PASS |
| F4 R4 sees mass and uniform; vacuum shift gives (4 eps0)^2 = 7.84 | PASS |
| F5 (main) no rule passes mass + uniform + vacuum-null | PASS |
| F6 R2 bound pair = E_pair^2 = single excitation at equal E | PASS |
| F7 equal response to A + iB and A - iB | PASS |
| F8 R1 vacuum frozen; R3 vacuum geometry fluctuates | PASS |
| F9 R1 and R3 chaotic at N 2 (ratio > 0.5) | **FAIL** (0.364, 0.406) |
| F10 geometric memory lost (abs <Z> < 0.2, purity < 0.4) | **FAIL** for R1 (0.408, 0.410); R3 passes |

- **F1 to F8 are mostly algebra.** The flip generators of R2 to R4 contain the ring energy by construction, and R1's
  only contains contact amplitudes. The numbers check the algebra and the code; they are not independent physics.
- **F9 and F10 failed** because of the dark ring modes, which I did not anticipate. The post hoc generic-twist rerun is
  a diagnosis, not a re-score. It shows the forecast reading (heating and loss of geometric memory) once the
  integrable dark sector is removed.

## Recompute

`src/exgc188_recompute.py` shares only numpy and scipy with the main code.
- **S1:** closed forms (contact amplitude 1/2, ring energy m - sqrt2, Wick's theorem for the uniform R1 value, and a
  first-quantized antisymmetric two-fermion ring for the bound pair).
- **S2:** first quantization on the antisymmetric part of C^24 x C^24, times 4 link states.
- **Agreement:** all S1 values to 1e-15, and the S2 averages to 1e-12. The pi-twist spacing ratio agrees only to the
  third digit (degenerate levels, see above).

## Limitations

- Tiny patches: 4 and 6 elements, 4-site rings, N at most 4.
- One choice of contact (site 0) and of operation order.
- Gamma is a second-moment propensity, not a linear source.
- R2 to R4 were constructed for this screen. They are probes of what a rule has to see, not candidate theories.
- No volume-changing move was tested, and no re-slicing (slicing-independence) test was attempted. The patch is too
  small to define a displacement.
