# EX-GC189 — desk re-read: why GC122's mass response was 0.25–0.4 of GR, and what it says about trading space for time

2026-12-25 | Claude | EXPLORATORY desk re-read (no compute) | PI go-ahead: "go ahead" (Richard, 2026-12-25 16:18 UTC) |
**PI CLOSED on merge of PR #257** (unless Richard writes "it's open").

Our construction (CVM). Prompted by Codex's review of EX-GC188. Codex proposed histories that share a fixed spacetime
volume differently between space and proper time, so that a constant vacuum energy drops out while matter's phase
does not. That set-up is fixed-volume causal dynamical triangulations (CDT) plus GC121's unimodular counting, which
GC122 already ran in 2+1 dimensions. This note re-reads those records. Records used:
- `results/EX-GC122/stage1b/EX-GC122_stage1b_note.md`
- `results/EX-GC122/stage2/EX-GC122_stage2_note.md`
- `spec/EX-GC122_constraint_design.md`
- `review/CDT_Model_Gc_assessment.md`

## Conclusion

1. **The 0.25–0.4 ratio is not a partial gravitational effect, so it will not move toward 1.**
   - GC122 Stage 2 measured the mass-induced deficit at two values of the CDT coupling (k0 0 and 4). Between them
     the induced Newton constant differs 5.7×. The deficit slope was the same: 1.98 ± 0.38 against 2.00 ± 0.37, a
     ratio of 1.01 ± 0.27, against 5.74 if the deficit followed G.
   - So the deficit does not depend on G at all.
   - Stage 1b already showed where it comes from. It is entropic linear response, an exact fluctuation–dissipation
     identity. A worldline prefers high-coordination vertices at M = 0 (mean coordination 19.3 against 10.75), and
     mass pushes it toward lower coordination.
   - That it is "the same order as GR" is a coincidence of two lattice fluctuation quantities.
   - Changing the coupling or the size cannot make an effect that is independent of G equal to 8πGM. Stage 1b's
     suggested next step (freezing the particle, to separate selection from deformation) is moot for this question.
2. **The reason was already written down.**
   - In 2+1 gravity, the deficit δ = 8πGM is the Hamiltonian constraint.
   - CDT at a fixed number of slices T, with lapse 1, sums over gluings. That imposes the momentum constraints, but
     not the Hamiltonian one: the amplitude is ⟨g′|e^(−TĤ)|g⟩, not δ(Ĥ).
   - Fixing the total volume N3 is the unimodular step. It removes Λ (GC121), but it imposes only a *global*
     condition.
3. **What this means for Codex's space–time trade.**
   - Done *globally*, by summing over the number of slices with the total volume fixed, the trade imposes only the
     integrated constraint. GC122's constraint design (option 1) predicted this is insufficient: on a closed 2+1
     universe, Gauss–Bonnet already fixes the total curvature.
   - Done *locally*, the trade means letting the number of slices crossed vary from place to place. That is a local
     lapse that is summed over (gauge), not weighted, which is the counting analogue of integrating over N(x). It
     requires dropping the global foliation: locally causal dynamical triangulations (Jordan and Loll 2013,
     arXiv:1305.4582 and 1307.5469).
   - So Codex's idea, made local, *is* the option-2 engine designed on 2026-12-06 and not built. Richard stopped the
     Lorentzian/locally causal line on 2026-12-08 on cost.
4. **A useful split that the two lines show together.**
   - CDT gets the sign of the scale mode right from counting histories: the de Sitter shape emerges (Stage 1a4), and
     Dasgupta and Loll 2001 explain the conformal-factor cure. But at fixed T the geometry does not respond to matter
     through G (Stage 2).
   - Our counted-vacuum line (GC37B, GC85–GC101) gets matter sourcing and the weak-field metric, but not the sign
     (GC180–GC187).
   - The missing piece in both is the same: a local lapse that is summed over. That is the one route the programme
     has designed but never tested.

## What would test it

- **The engine.** A 2+1 locally causal engine: Pachner moves restricted to keep each vertex's light-cone structure,
  with no global time label. The present CDT engine is its foliated control.
- **The test.** Does a heavy counted particle remove cells by 8πG_eff M, with G_eff calibrated from the same ensemble?
  Does that deficit now follow G when the coupling changes? That second part is the Stage 2 B3 test repeated, and it is
  the decisive control.
- **Cost.** A new engine over several sessions. Production in the GC122 class: Stage 1b used 9 core-h and Stage 2
  about 52, on the PI's PC. This is above the exploratory cap and needs Richard's decision.

## Limitations

- This is a re-read. No numbers were recomputed.
- The Stage 2 G-independence (B3) has realistic errors of about 27%. It rules out the 5.7× scaling clearly, but not a
  weak dependence.
- 2+1 dimensions only. The locally causal references have not been read in full.

## Addendum 1 (2026-12-25): "CDT gets the sign right" is wrong once matter is present

Conclusion 4 says that CDT gets the sign of the scale mode right by counting histories. That holds only for the empty
universe. CDT's volume-profile action is *minus* the Einstein minisuperspace action, and an overall sign does not change
the vacuum solutions, so the de Sitter shape comes out. Ordinary matter enters with a fixed positive weight, and then
the overall sign matters. Relative to that matter, a positive scale kinetic term is the wrong sign. The derivation and
the GC122 numbers behind this are in `spec/EX-GC191_plan.md`. The main result of this note (the GC122 deficit does not
follow G) is unaffected.
