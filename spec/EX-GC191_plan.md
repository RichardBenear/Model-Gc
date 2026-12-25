# EX-GC191 plan: does counting gluings give gravity the right sign relative to matter?

2026-12-25 | Claude | EXPLORATORY | Plan: Richard, 2026-12-25 17:39 UTC, "go ahead with both". **Run approved** 2026-12-25
18:14 UTC: "yes, add the signed-weights and let's see what patterns arise. Go ahead." CVM, our construction.

## Conclusion of the paper step

**Writing the plan largely answered the question, and the answer is unfavourable.** Counting gluings gives the spatial
scale a kinetic term of the wrong sign relative to ordinary matter. Matter would then make expansion speed up (as if it
repelled) instead of slowing it down. The run below checks that derivation on the exact count. I expect it to confirm it.

## The argument

Let V be the spatial volume of a slice, N its thickness (the lapse), M the total rest energy of a fixed number of
particles, and λ the vacuum energy per volume. In d ≥ 2 space dimensions a^(d−2) ȧ² = V̇²/(d² V), so the scale kinetic
term always has the form V̇²/V.

| | Hamiltonian of the scale | constraint after summing over N | effect of matter |
|---|---|---|---|
| General relativity | −c V p² + λV + M | c p² = λ + M/V | slows expansion: attraction |
| Counting gluings, positive weights | +k V p² + λV + M | k p² = −(λ + M/V) | speeds expansion up: repulsion |

- **Why the counting term is positive.** The number of gluings falls as exp(−(ΔV)²/(4V)) when the volume changes (EX-GC190
  with n = 2V). Composing thin layers makes this a diffusion, whose generator is H = +V p² + λV. A transfer matrix with
  positive weights and this generator can only give k > 0.
- **Why matter is also positive.** A particle history of proper time τ has weight exp(−Mτ), so M adds to H.
- **Why λ cannot rescue it.** At fixed spacetime volume λ is an integration constant and may take either sign, so
  expansion as such is possible. The discriminator is the M/V term alone. Its sign relative to p² does not depend on λ.
- **No step in this argument uses imaginary time.** The same H generates exp(−H) and exp(−iH), so the constraint
  H = 0 is the same in both. What is assumed is that H = −ln T is the right real-time generator.

**Supporting evidence already in the records.**
- GC122 Stage 2 (2+1 CDT) fitted the kinetic coefficient 1/Γ. It is **+0.228** with no gravity action (k0 = 0) and falls
  to **+0.040** when the inserted gravity action is strengthened (k0 = 4). Counting pushes the coefficient up and the
  gravity action pushes it down. It is positive in both cases; Friedmann's sign needs it to be negative.
- EX-GC180 R0b: the PV-weighted counted sea gives L = −(3/8πG) a ȧ²/N, which is negative as GR requires.

**Consequence.** Counting stiffness does not supply Einstein's scale term; it competes with it. If a model has both, the
induced negative term must be larger than the counting term. EX-GC190 and EX-GC189 suggested the opposite; both notes now
carry a correction.

## Prior-work check
- **Question:** does the scale kinetic term from gluing counts have Friedmann's sign relative to conserved matter?
- **Searches run:** "minisuperspace", "transfer matrix", "Friedmann", "conformal factor".
- **Closest studies:**
  - GC179: the Euclidean 4D counted vacuum gives Friedmann's scale term, −5.94 against −6.
  - GC180 R0b: the same sign in real time, with PV weights.
  - GC122 Stage 2: at a fixed number of slices the mass response does not follow G; 1/Γ is positive.
  - GC190: the gluing count gives −d²/(2n).
- **What is new:** variable slice thickness and conserved particle histories together with the gluing count.
- **Could existing data answer it?** Partly: the sign of 1/Γ from GC122, combined with the argument above.
- **Would the result change our direction?** Yes. It decides whether gluing counts can be the source of gravity's scale
  term or only a competitor to it.
- **Class:** discovery (small; the paper step has done most of it).
- **Recommendation:** run. It takes seconds and tests the derivation on exact counts, including particle histories
  placed on the lattice.

## The test

**Geometry.** 1+1 strips with slice lengths l = 1 to 600. One layer has
T0(l1, l2) = C(l1+l2, l1) · 2^−(l1+l2) · exp(−λ(l1+l2)/2). This is a toy for one scale variable. Real 1+1 gravity has no
Friedmann equation, but the kinetic term has the same V̇²/V form as in higher dimensions.

**Variable thickness.** Sum over the number of layers: G = Σ_n (e^−M T0)^n = (1 − e^−M T0)^−1. Away from the source,
each column ψ satisfies e^−M T0 ψ = ψ, which is the lattice form of the constraint. This is one global lapse per history;
the uniform sector needs no more.

**Matter.**
- Arm A: a fixed number of particles, each with weight e^−m per layer, so M is the total mass.
- Arm B: one explicit particle history on the lattice links. The count of upward links from a marked vertex multiplies
  T0 by (l1+l2)/l1.

**Reading.** κ(l) = −d ln ψ/dl on the decaying side of the source. Since p² = −κ², the argument predicts κ² = λ + M/l
with unit coefficient. The matter response is R(l) = l · ∂κ²/∂M, by central difference in M. GR's sign is R < 0.

**Control arm C.** The same reader is applied to a Hamiltonian with the kinetic sign reversed by hand (GR's sign). There ψ
oscillates, κ² is read as ψ″/ψ, and R must come out negative. If it does not, the reader is faulty and nothing is scored.

**Parameters.** λ = 0.01 and 0.02; M = 0.1 ± 0.05; readings at l = 50 to 200; source at l = 20. Repeat with l up to 900 to
check the box edge.

**Vacuum offset.** Multiply every layer by exp(−δ(l1+l2)/2) with δ = 0.01 and compare distributions at fixed total volume.

**Trap to avoid.** In Arm B the count itself gives each particle a free weight of about ln 2 per layer, so the effective
mass is about m − ln 2 and can be negative for a light particle. That offset would imitate Friedmann's sign. Only the
derivative with respect to m is scored.

## Forecasts (to be copied unchanged into the LOG row before any run)

| | Forecast | Meaning |
|---|---|---|
| G1 | Control arm C gives R < 0 throughout l = 50 to 200 | the reader can see GR's sign (gate) |
| F1 (main) | Arm A: R > 0 at every reading and both λ, mean within 10% of +1 | **not** Friedmann's sign |
| F2 | Arm A: ∂κ²/∂M falls as l^s with s = −1 ± 0.1 | matter dilutes as dust |
| F3 | The vacuum offset leaves fixed-volume distributions unchanged to 1e-10; M = 0.1 changes them by more than 1e-3 | vacuum energy drops out, matter does not |
| F4 | Arm B: R > 0, mean within 15% of Arm A | explicit particle histories do not change the sign |

F3's first half is an identity and only checks the code.

## What each outcome means
- **F1 and F4 hold (expected).** Gluing counts are ruled out as the source of gravity's scale term, for any positive
  weights with this generator. The locally causal engine loses its main motivation as a mechanism test, because freeing
  the local lapse would impose a constraint with the wrong matter sign. Attention returns to where the negative term comes
  from. So far only the PV-weighted vacuum has supplied it.
- **F1 fails with R < 0.** The derivation is wrong, and gluing counts become a serious mechanism candidate.
- **F4 fails while F1 holds.** How particles sit on the lattice matters, and Arm B needs its own study.

## Limits
- Uniform sector only, with one global lapse. It says nothing about local tent moves or whether they are a gauge freedom.
- In 1+1 the kinetic term comes from counting alone. In higher dimensions the V̇²/V form with k > 0 is taken from GC122's
  fits (2+1), not derived.
- Only positive real weights are covered. Weights with signs or phases (fermion loops, PV partners, an inserted action)
  escape the argument, and that is where GC180 found the negative sign.

## Cost and checks
Dense linear algebra, seconds; own stop 0.02 core-h. Separate recompute: solve the constraint equation by a power-series sum
over layers instead of the matrix inverse, and compare κ² with the known 1+1 CDT continuum Hamiltonian −l ∂² + λ l.

## Amendment 1 (2026-12-25, before any code was run): signed weights, and two corrections

**Corrections to the set-up above**
- **Missing factor.** T0 must carry an extra 1/2 per layer. The sum of C(l1+l2, l1) 2^−(l1+l2) over l2 is exactly 2, and
  that constant would act as a negative mass of ln 2 and make the sum over layers diverge.
- **Arm B offset.** The link factor (l1+l2)/l1 is about 2, so Arm B is run at m = ln 2 + M, with the same M as Arm A.
- **Arm C reader.** The outgoing complex solution is used, so that nodes of a real oscillating ψ do not spoil the reading.

**Arm D: signed and complex weights.** Let S(p) be the sum over size changes d of weight × exp(ipd). The kinetic
coefficient is k = −(1/2l) d² ln S/dp², so positive weights give k > 0 at p = 0. Patterns tested:

| | Pattern | Forecast |
|---|---|---|
| D1 | Changing size carries a relative minus: T = (1+a) − a T0, a = 0.5 and 1 | S1: R = −1/a (GR's sign), mean within 15% |
| D2 | Signed inverse of the count, T0^−1 (the inclusion–exclusion inverse) | S2: R = −1 within 10% |
| D3 | A minus for each exchange of an up cell and a down cell (q-binomial at q = −1) | S3: R > 0, still not GR's sign |
| D4 | A minus for each switch between up and down cells round a closed slice | S4: exactly no effect |
| D5 | Phase exp(iβd²/4l), β = ±2, with real matter weight e^−M and with matter phase e^−iM | S5: Re R = +1 for real matter; Re R = β for phase matter, within 15% |
| D6 | Catalogue at l = 100: every sign rule periodic in d with period 2 to 8, plus 2000 random sign patterns | S6 (main): GR's sign appears at p = 0 in at least 10% of random patterns, but **never at the dominant mode** (the largest \|S(p)\|) |

**Why S6 is expected.** At the largest |S(p)| the curvature of ln|S| cannot be positive, so k ≥ 0 there. A sign rule can
give the smooth universe GR's sign only if other, rapidly oscillating modes outweigh it. If this holds, signs alone are
not enough for a sum that is dominated by its largest term. The escape is pure phases, where |S| = 1 for every mode and
nothing dominates. The catalogue tests the code and measures how common the pattern is; the first half is a theorem.

**Reading of Arm D.** Any pattern with R < 0 describes what a natural rule would have to supply. It is not evidence that
the vacuum supplies it.
