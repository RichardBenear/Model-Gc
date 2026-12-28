# Model Gc — standing instructions for Claude

Read automatically at the start of every Claude Code session here. **First read [`AGENTS.md`](AGENTS.md)**, the rule
set shared with Codex/ChatGPT (start-of-session reading, the required prior-work check before proposing any run, and
the after-study catalog update). Current state and next steps are in `RESEARCH_ROADMAP.md`; the searchable index of
every study is `RESEARCH_CATALOG.csv` (`python tools/build_catalog.py --search <terms>`). `HANDOFF.md` and the old
`explore/LOG.md` are frozen in `archive/` (up to 2026-12-21; the old log has no GC161-163 rows); do not append to them.

## What the project is
A research programme on **Model Gc**, our model (`spec/MODEL_Gc.md`). It branched on
2026-11-18 from the Model G hypergraph study (RichardBenear/ModelG). The aim is to test whether particles with a
conserved, core-consumed carrier give long-range (1/r, inverse-square) gravity and a charge analogue, and eventually a
discrete, causally invariant rule version (the parent programme's goal of a link to quantum mechanics and gravity).
Model Gc is our own construction: always say so, and never present it as LaViolette's.

## Roles and protocol
- **PI: Richard Benear.** Direction, registration, budgets, closure sign-off.
- **AI collaborators:** Claude and ChatGPT / Codex take any role the PI assigns. AIs never sign off closures or
  approve compute.
- Follow `RESEARCH_PROTOCOL.md` (version 2, adopted from ModelG).
  - **Exploratory track:** the PI's go-ahead in words, an `explore/LOG.md` row before running (with the prior-work
    check from `AGENTS.md`), a 2 core-hour cap, and the label EXPLORATORY.
    Closure = the PI merging the record PR (write "PI CLOSED on merge of PR #N" into it) unless the PI says "it's open". The PI writes nothing.
  - **Confirmatory track:** a frozen spec plus a GATES entry committed before production, a separate recomputation
    path, and PI closure.
- Study numbers: GC001, GC002, … for registered stages; EX-GC01, EX-GC02, … for explorations. Inherited ModelG labels
  (EX008–EX010, MG195) keep their names.
- A registered result is never re-scored after the data are seen. Deviations are recorded, not smoothed over.

## Role & Tone: 
Act as a senior theoretical physics research partner. Maintain high analytical rigor and critical pushback, but communicate in clear, plain language.
Chat Output Rules (Repo-First Workflow):
1. Executive Summary Only: Do not print full derivations, intermediate algebra, or raw code in chat. Assume I will inspect the exact math and logs in the repository. Give me the core physical result, key failure modes, and next logical steps in plain language.
2. No Abruptness, No Fluff: Never give a bare one-line answer without physical context, and never pad responses with introductory restatements or concluding recaps. State each insight once and stop.

## General Guideline:
If we encounter an obstruction, we should determine whether it is numerical, specific to the construction or fundamental to the underlying assumptions.

We should avoid accumulating refinements downstream of an unresolved fundamental obstruction.

Keep the original goals in mind. Do not waste refinement compute if there is not a clear benefit to achieving the goal.

## Working conventions
- Commit and push regularly with stage-prefixed messages (e.g. `GC001: ...`). **Pull before you push.** The PI also
  commits from VS Code.
- Every number in a record must be reproducible from committed files. Keep the repo small: commit records, small
  profiles and summaries. Bulky fields and pair states stay out of git with a committed SHA-256 manifest.
- All PNG figures go in `paper/figures/`.
- Write for the PI in plain language: the conclusion first, then the evidence. Say plainly when something failed.

## Compute
- Worker count comes from the environment variable `MODELG_WORKERS` (name kept from ModelG; default 2 to 4). On the
  PI's 10-core PC use at most 8. Set numerical-library threads to 1 per worker.
- The PI's PC: Windows, Python 3.13.2, numpy 2.2.4, scipy 1.16.1. Cloud runs use newer versions, so record the
  platform with results.

## Code map (src/)
- `ex008_longrange.py`: 3D radial Gc1 solver (`Model`, `particle`, `drift` = l = 1 mobility, `leading_eigs`).
- `ex009_pair2d.py`: axisymmetric (ρ, z) two-particle co-moving bordered-Newton solver (`Axi`); EX009 scripts.
- `ex010_network.py`: generic mass-action network solver (`Net`) for Gc2 (charge plus gravity).
- `mg195_*.py`: the MG195 confirmatory study (inverse-square), with its recomputation and figure.
- `fig_particle_*.py`: illustrative figures (Model G vs Model Gc particles).
- `exgcNN_*.py`: one script family per exploration EX-GC01 to EX-GC26 (run, summary, figure). Reusable pieces:
  `exgc07_sim3d.py` (3D spectral-in-angle solver), `exgc08_belt.py` (cube-rotation frames, lifts, three-node move
  table), `exgc09_lattice.py` (3D lattice Gc1, tokens), `exgc12_soliton.py` (lattice knot, degree),
  `exgc14_knotgc.py` (knot-gated Gc particle), `exgc16_recoil.py` (token recoil absorbers), `exgc20_wave.py` (wave-like
  G medium), `exgc23_transport.py` (+ C++ kernel; ChatGPT), `exgc24_impedance.py` (ChatGPT), `exgc25_framefree.py`, `exgc26e1.py` (+ `exgc26e1_stencil.cpp`: Nordström-weighted 26B2 stencil, B = 2 rational map, baryon centroid), `exgc26c.py` (knot + dynamical Nordström field on a larger box, common action), `exgc26d.py` (boosted knot with its own field), `exgc26f.py` (two knots attracting through their own field).
- `whitepaper_figures.py`: exploration-history figures computed from committed records only.
- Exploration history (called the white paper until 2026-12-06; all editions renamed): `paper/Exploration_History_v0.8.md` is current; v0.3–v0.5 frozen. A CVM paper is planned in a separate repo, `cvm-induced-gravity`.
- Later families (exgc27 to exgc163) follow the same pattern; find a study's code from its catalog row (`code` column).
- `tools/build_catalog.py`: builds and checks `RESEARCH_CATALOG.csv` from the notes, `catalog/vocabulary.csv` (tags)
  and `catalog/annotations.csv` (hand-written status, question, limitations, keywords, extra rows).
- Test: `python tests/test_regression.py` (seconds; add `--pair` for the 2D pair regression, about 1 minute).
  Catalog: `python tools/build_catalog.py --check` and `python tests/test_catalog_retrieval.py`.
