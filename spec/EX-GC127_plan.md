# EX-GC127 plan — clock rates and cell shapes as the vacuum's own variables (static, number = volume)

2026-12-08 | EXPLORATORY | Claude | PLAN ONLY, NOT RUN. Richard: "yes, go ahead" (19:54 UTC) to planning option 1 (make the clock rates the vacuum's own variables). Needs his go-ahead and a compute cap before anything runs. **Requested cap: Stage 1, 2.5 core-h (in-run stop 2.3), cloud, 4 workers.** Stage 2 (nonlinear) is outlined only and will get its own plan and cap. CVM, our construction.

## Summary first

1. **Redoing the GC37B counting with number = volume (GC121's open item) changes what "a mass curves space" must look like in cell terms.** If each cell is one fixed unit of proper 4-volume, the GC37B pattern (clock N, all spatial links 1/N) is not allowed, because its cells hold N⁻² units of volume. Isotropic cells that obey number = volume give light bending of only **2/3 of GR** (PPN γ = 1/3). GR is still possible, but its cells are **anisotropic**: around a point mass, Schwarzschild's own coordinates are exactly number = volume at every strength (clock N, radial links 1/N, tangential links unchanged, so g_tt g_rr = −1). Around a planar mass, the linear pattern is clock N, normal link N, transverse links 1/N.
2. **The desk check already answers the raw question, and the answer is no.** If the clock rate is freed on the CVM's fixed, labelled lattice, with nothing imposed and nothing subtracted, the vacuum charges a uniform clock-versus-space change a **tachyonic** cost. I read this from existing GC124 records (s = 1/2): m ≈ **1.51μ**. It is the same lattice artefact as GC124's graviton mass (2.05μ for ×), because the Euclidean lattice counts time like space (checked: t ↔ x symmetric to 2e-9). So **a freed clock rate is not long-range at any scale we can reach**. A mass would change nearby clocks only within about one matter Compton length.
3. **This is how GC127 differs from GC95/96.** There, N was one imposed field, the spatial links were tied to it (the 37B family, which puts light bending ×2 in by hand), G was set by a declared coupling, and the uniform part of N's vacuum response was removed by local normal ordering (LNO, GC86). Those choices are what made N long-range. GC127 removes the imposed family and the declared G, and tests whether γ and G come out of the vacuum.
4. **Stage 1 (the run requested).** Free all static metric components per cell and impose only number = volume. Remove the uniform part with LNO generalised to cell shapes, which under number = volume can remove only the non-covariant lattice term, because GC121 showed Λ is already gone. Solve the linear static response to a mass. Forecast: clocks slow near the mass, γ = 1 and G_clock = G_tensor, each within 2%. The raw kernel is reported beside it and forecast to show no Newtonian window.
5. **What this means for the mechanism.** In the CVM the clock rate is a **constraint (a Lagrange multiplier), not a free field**. The vacuum's static energy has a saddle, not a minimum, at GR's solution, which matches GC102 and GC122 Finding 1. A free local clock rate gets a mass, from entropy (GC122) or from the lattice (here). So the open mechanism question becomes which rule removes that mass. LNO is a rule we choose. Summing over relabellings, i.e. random cells as in causal sets, would remove it by symmetry (see "After GC127").

## Part 0 — the 37B counting with number = volume (paper; done in this plan)

**Setting.** Static metric per cell: tick rate N (proper time per tick) and proper link lengths a_i. Number = volume (GC121) means each cell is one unit of proper 4-volume: N a_x a_y a_z = 1. Under rule U (GC99/GC101: weight = lapse × proper volume × proper densities), a body's mass term then weighs N per cell. So **clocks still set the redshift and Newtonian pull, exactly as in 37B.** What changes is the spatial cells.

**Isotropic cells fail.** With a_x = a_y = a_z = A, number = volume gives A = N^(−1/3). In weak field, N = 1 + Φ, the spatial metric is (1 − 2Φ/3)δ_ij. Against the PPN form (1 − 2γΦ)δ_ij that is **γ = 1/3**, so light bends by (1 + γ)/2 = **2/3 of GR**. In 37B, isotropic coordinates were used, where the count of cells is not proper volume (√−g ≈ 1 + 2M/r).

**GR in number = volume cells.**
- **Point mass:** Schwarzschild's metric in Cartesian-labelled cells has √−g = 1 exactly, at every strength. Each cell has tick N = (1 − 2M/r)^½, a radial link 1/N, and tangential links of 1. So g_tt g_rr = −1 is an exact, nonlinear number = volume identity. Light bending is GR's ×2, because rule U reproduces covariant Maxwell weights (GC101).
- **The other number = volume form** is Painlevé–Gullstrand: lapse 1, flat cells, and an inward flow (shift) at the escape speed (GC122 Finding 2).
- **Planar mass, linear order (used in Stage 1).** Momentum q is along the normal. Number = volume fixes the scalar gauge completely: no volume-preserving static diffeomorphism acts on the scalar sector. Linearised Einstein–Hilbert then gives:
  - h_⊥ = −h_tt, so the transverse links scale as 1/N (this is γ = 1);
  - h_nn = h_tt, so the normal link scales as N.
  - Check: N · N · N⁻² = 1.

**The static GR solution is a saddle, not a minimum.** With h_tt = A, h_nn = B, h_yy = h_zz = C and q along the normal, the static Euclidean Fierz–Pauli form is L = −q²(C² + 2AC), with B dropping out (gauge). Its determinant is negative, so it is indefinite. The clock component enters linearly in C and acts as a Lagrange multiplier that enforces C = −A. So the vacuum does not *minimise* over clock rates; it makes the configuration stationary. Stage 1 therefore solves the linear stationarity equations; it does not minimise.

## Desk check (post hoc on GC124 records, disclosed; not a forecast)

`src/exgc127_stage0.py` → `results/EX-GC127/EX-GC127_stage0.json`. It uses GC118's design A at s = 1/2 (μ = 0.05, L 28), with the uniform invariants a, b, c of the hypercubic form a Σh_μμ² + b Σ_{μ≠ν} h_μμh_νν + c Σ_{μ≠ν} h_μν².

| Quantity | Value | Meaning |
|---|---|---|
| a, b | 1.563e-5, 1.606e-5 | a ≈ b is the Λ pattern (GC121); number = volume removes it |
| t ↔ x check: lapse uniform record vs 16a | 2.5006e-4 vs 2.5006e-4 (2e-9) | the lattice counts time like space |
| a − b (clock-vs-space, and the + polarisation) | **−4.29e-7** | **tachyonic**, m = **1.51μ** |
| c (× polarisation) | −7.89e-7 | tachyonic, m = 2.05μ (GC124) |

Under number = volume (tr h = 0), every traceless diagonal static deformation costs (a − b)Σh_μμ². That includes clock-vs-space, h = diag(1, 1, 1, −3)/√12. This cost is negative-definite and about 200× larger than the Einstein–Hilbert term at q = 0.1μ. So **with nothing removed, a mass's effect on clocks is short-range at accessible scales.** In GC124 the artefact shrinks with s only as s^0.54, so brute-force continuum extrapolation is out of reach (it would need L in the thousands).

## Stage 1 — the static response with nothing imposed but number = volume (requested run)

**What is free.** Every static metric component per cell in the scalar sector: h_tt (clock), h_nn (normal link) and h_⊥ (transverse links, h_yy = h_zz). The only constraint is number = volume, h_tt + h_nn + 2h_⊥ = 0 (exp parametrisation, GC121). Nothing else is imposed: no counted family, no declared G, no N stiffness.

**The removal rule (LNO generalised to cell shapes).** Each cell's vacuum is measured relative to a uniform vacuum with that cell's shape, so the uniform response is subtracted. GC86 did this for N alone. Under number = volume, the covariant uniform part is a constant (Λ, GC121), so this subtraction removes only the non-covariant lattice term (a − b, c). It is still a rule we choose, and the note will say so.

**Engine.** `exgc116.resp` (Whitney rule, mapped grid a = 0.9, V_R spinor term), GC118 design A at s = 1/2:
- physical flavours 0.05, 0.10, 0.15 (weight +1);
- PV flavours 0.20, 0.25, 0.30 (weights from STr M⁰,², ⁴ = 0);
- L 28; momentum q = 0.1μ = 0.005 along index 0 (space), static (no time component).

**Jobs.** These are 7 flavour masses (GC124's base set, with 0.35 kept so the GC119 variants can be reported) × 6 responses at q:
- the three diagonals h_tt, h_nn, h_⊥;
- the three pair sums (h_tt + h_nn, h_tt + h_⊥, h_nn + h_⊥), for the cross terms by polarisation.

That is 42 jobs at about 175 s each (GC124 timing at L 28), about **2.0 core-h**. The uniform parts come from the existing GC124 L 28 uniform records (a, b, c), the same practice as GC124's covariance scores.

**Analysis** (scorer and recompute written and committed before production).
- K(q) = [Π(q) − Π_uniform]/q̂² in the 3×3 scalar sector (LNO), and the raw kernel Π(q) beside it.
- Impose number = volume (eliminate h_nn) and solve the 2×2 stationarity equations for a unit mass source coupled to h_tt.
- Readouts: clock shift φ = h_tt/2, transverse ψ = h_⊥/2, **γ = −ψ/φ**, and G_clock from q̂²φ.
- **Positive control:** the same solver applied to a continuum Fierz–Pauli kernel normalised to the measured TT stiffness F(0) of the same design (GC124's balanced 'tim' − 'uni' xy). That is G_tensor. The control must return γ = 1 and h_nn = h_tt to round-off, which validates the sign and normalisation conventions.

**Gates (scored first).**
- **G1, t ↔ x cross-check.** Three of the new entries have mirror images in existing GC124 records with momentum along time: h_tt–h_tt at q along x equals GC124 'tim' xx, and the h_tt + h_yy combination (built from the new entries) equals 'tim' xxyy. The balanced kernel entries must agree to ≤ 1e-6 relative to F(0). If G1 fails, the readings are unresolved.
- **G2, control.** The Fierz–Pauli control returns γ = 1 and B = A to ≤ 1e-10.

**Frozen forecasts.**

| | Forecast | Pass if |
|---|---|---|
| P1 | Clocks slow near a positive mass: φ < 0 (LNO kernel) | sign right |
| P2 | Light bends by GR's amount: γ = −ψ/φ = 1 | \|γ − 1\| ≤ 0.02 |
| P3 | One G: G_clock/G_tensor = 1 (GC124 one-G 0.2490) | within 0.02 |
| P4 | Planar number = volume cell pattern: h_nn/h_tt = 1 (normal link ∝ N) | within 0.03 |
| P5 | Raw kernel (nothing removed): the uniform term dominates. \|Π_uniform\| on the clock-vs-space direction exceeds the q² part at q = 0.1μ by ≥ 50×, and the raw stationary solution is not ∝ 1/q² | both hold |

P5 is a consistency statement, because its main number is already known from the desk check. P1–P4 are the test, and they are forecast. **The reading is frozen:** if P1–P4 pass, the CVM vacuum by itself selects GR's static clock-to-space relation (γ = 1) and one G, with no imposed metric family. That holds once the lattice artefact is removed by the LNO rule. If P2 fails, γ is not selected by the vacuum, and 37B's ×2 had been put in by hand.

**What Stage 1 does not test:** nonlinear strength, dynamics, or whether the LNO rule itself can be derived.

**The knot.** A relaxed B = 1 knot is a Laue-balanced static source (∫T_ij = 0; GC96 active = passive = inertial to h²). Beyond its size it therefore enters exactly like the point mass: same γ, with G times its energy. No knot run is needed at linear order. Stressed knots are not static sources (GC84) and are left out.

**Cost and place.** About 2.0 core-h estimated (cloud, 4 workers, about 35 min wall). Cap 2.5, in-run stop 2.3. If the PI wants the trend, s = 1/√2 at L 24 adds about 1.2 core-h (it needs new xx/xxyy uniform records); it is not included in the cap.

## Stage 2 — nonlinear strength (outline only; separate plan and cap)

A direct strong-field star needs the vacuum in 3D real space with an inhomogeneous metric. That is beyond the current engines: per-cell vacuum energies with PV weights of ±11 need about 1e-10 relative precision. The feasible route keeps planar symmetry, where the static vacuum is a sum over (q₀, k⊥) of 1D chains along z. Their log-determinants and gradients are block-tridiagonal, costing O(L_z · 16³) each, so exact nonlinear energies are affordable.

1. **Nonlinear covariance (the premise for GR at all strengths).** Volume-preserving pure-gauge deformations at amplitudes up to 0.5 must cost nothing beyond the lattice artefact:
   - a time shift t → t + τ(z), the PG "flow" form;
   - a spatial shear x → x + s(z).

   Forecast: the cost ratio to a physical TT deformation of the same amplitude stays at the linear gauge-identity level (≤ 5%) and does not grow with amplitude. With linear one-G (Stage 1) and locality, Lovelock's theorem then fixes nonlinear GR (EH + Λ, with Λ removed by number = volume).
2. **Second-order clock-to-space relation around a planar sheet.** Planar GR is unusual at nonlinear order: the exteriors are Taub or Rindler, and a static dust sheet needs a surface pressure. So the GR forecast must be worked out on paper first, for the counted source's actual stress. Do this only if the paper forecast is clean.

Cost estimate after the engine is built: about 2–5 core-h (the PC is fine). The cap will be requested with the Stage 2 plan.

## After GC127 (not requested): removing the clock-rate mass by symmetry instead of by rule

The desk check and GC122 Finding 1 point the same way. A free local clock rate gets a mass, from the lattice here and from entropy in CDT. LNO removes the lattice mass by a rule. Random cells with number = volume (Poisson sprinkling, as in causal sets) are statistically invariant under **every** volume-preserving linear map, so a uniform clock-vs-space or shape change costs exactly nothing on average. That would remove the artefact without any rule, and it merges option 3 (where counting comes from) into this line. The open problem is that geometry then lives in the point configuration, not in metric variables, so the vacuum must weigh configurations. That is CDT Stage 2's difficulty, which we would need to approach differently (for example, quenched sprinklings in a fixed curved background and a test of the vacuum's stationarity there). I would design that after Stage 1.

## Drift check

This plan is on the mechanism goal: it asks whether "mass slows clocks and bends light" is the vacuum's own doing once nothing is imposed. Plainly, part of the answer is already in: on the labelled lattice, a freed clock rate is not long-range unless a rule removes the lattice term. Stage 1 checks whether everything else (γ, one G) then comes out by itself.

## Records and protocol

- Records: `results/EX-GC127/records/*.json` (small).
- Before production: driver `src/exgc127.py`, scorer, recompute (direct 3×3 algebra with a different elimination order and hand-written Fierz–Pauli control), and the LOG entry.
- Platform recorded per job. Closure by the PI only.
