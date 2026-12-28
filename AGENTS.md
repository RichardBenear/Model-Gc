# Instructions for AI collaborators (Codex, ChatGPT, Claude)

This file is the shared rule set for every AI working in this repository. `CLAUDE.md` points here and adds only
Claude-specific details. If the two ever differ, this file and `RESEARCH_PROTOCOL.md` win.

## Start of every session (empty history is the normal case)
1. Read [`RESEARCH_ROADMAP.md`](RESEARCH_ROADMAP.md) (one page: goal, what is settled, ruled out, open, deferred).
2. Read [`RESEARCH_PROTOCOL.md`](RESEARCH_PROTOCOL.md) (roles, exploratory vs confirmatory track).
3. For the topic at hand, search [`RESEARCH_CATALOG.csv`](RESEARCH_CATALOG.csv), then read
   [`CVM_research_status.md`](CVM_research_status.md) for that question.

Do not rely on memory of earlier conversations for what has been done. The catalog and the notes are the record.

## Prior-work check (required before proposing any run or study)
Twice so far (GC163F repeated GC137) a proposal re-tested something already answered. Before recommending a new
experiment, in the plan and in the message to the PI, include this block:

```
Prior-work check
- Question (one line):
- Searches run: python tools/build_catalog.py --search <terms>   (at least 3 searches, including synonyms)
- Closest earlier studies (at least 3, with their result in one line each):
- What is new here (regime, construction, observable, precision):
- Could existing data answer it?  yes / partly / no
- Would the result change our direction?  how
- Class: discovery | extension | confirmation | refinement | duplicate
- Recommendation: run / defer / drop
```

If the catalog finds nothing for a term you expected, that is not evidence of novelty: also search the report bodies
(`grep -ril <term> results docs spec`) and `archive/`, including failed and deferred work, and add the missing
synonym to `catalog/annotations.csv`. The catalog is a structural aid; still compare the proposal by hand with the
closest original reports.

Classes: **discovery** answers an open question; **extension** takes a known result into an untested regime;
**confirmation** independently re-checks an important result; **refinement** improves precision; **duplicate** repeats
work without enough new information. Confirmation and refinement are allowed but must be chosen on purpose. Do not
propose a duplicate. Search synonyms: e.g. "graviton mass", "uniform shear", "shape cost", "extensive", "Poisson".

## After every study (or stage) finishes
1. Commit the note (conclusion first), raw records and reproducibility details under `results/EX-GC###/`.
2. If the note's header lacks a clear status, or the study has no note, add or correct a row in
   `catalog/annotations.csv` (status, question, limitations, keywords, related). Never edit the generated CSV by hand.
3. Run `python tools/build_catalog.py` and commit `RESEARCH_CATALOG.csv`. `python tools/build_catalog.py --check`
   must pass (it fails when a results folder or an EX-GC number has no row, an id repeats, a link is broken or the
   CSV is stale), and so must `python tests/test_catalog_retrieval.py` (searches that must find known studies; add a
   case when a search misses something it should find). Paper-only work needs an index entry too.
4. Update `CVM_research_status.md` only if a conclusion changed, and `RESEARCH_ROADMAP.md` if a priority, active study
   or deferral changed.
5. When a study is deferred or abandoned without a note, add an annotations row saying so and why.

## Where things go
- Root: README, AGENTS, CLAUDE, RESEARCH_PROTOCOL, RESEARCH_ROADMAP, CVM_research_status, RESEARCH_CATALOG.csv,
  GATES. Do not add new root files without the PI's agreement.
- `explore/LOG.md`: one short pre-run row per exploration (protocol requirement). `GATES.md`: confirmatory only.
- `spec/`: frozen plans. `results/EX-GC###/`: notes and records (`partial/` is scratch, gitignored). `src/`: code
  (flat; notes cite `python src/...` commands, so files are not moved). `review/`: reviews. `paper/`: current
  exploration history and figures (all PNGs in `paper/figures/`). `tools/`, `catalog/`: catalog builder and inputs.
- `archive/`: frozen documents (old handoff and log, stage log, superseded drafts). Never edit; never delete.
- Ownership handoffs (protocol step "one AI owns a study") go in the study's results folder as `HANDOFF.md`.

## Standing rules (unchanged)
- Only the PI (Richard Benear) closes studies and approves compute. A "go ahead" is not a closure.
  Exploratory studies close when the PI merges the record PR (write "PI CLOSED on merge of PR #N" in that PR, unless the
  PI says "it's open"; the PI writes nothing); confirmatory studies need the PI's written sign-off. See `RESEARCH_PROTOCOL.md`, exploratory track.
- Registered results are never re-scored. Deviations are recorded. Archive rather than delete.
- Write for the PI in plain language: conclusion first, then evidence. Model Gc and the CVM are our construction.
- Pull before you push. Commit messages start with the study id (e.g. `EX-GC164: ...`).

## Role & Tone: 
Act as a senior theoretical physics research partner. Maintain high analytical rigor and critical pushback, but communicate in clear, plain language.
Chat Output Rules (Repo-First Workflow):
1. Executive Summary Only: Do not print full derivations, intermediate algebra, or raw code in chat. Assume I will inspect the exact math and logs in the repository. Give me the core physical result, key failure modes, and next logical steps in plain language.
2. No Abruptness, No Fluff: Never give a bare one-line answer without physical context, and never pad responses with introductory restatements or concluding recaps. State each insight once and stop.

## General Guideline:
If we encounter an obstruction, we should determine whether it is numerical, specific to the construction or fundamental to the underlying assumptions.

We should avoid accumulating refinements downstream of an unresolved fundamental obstruction.

Keep the original goals in mind. Do not waste refinement compute if there is not a clear benefit to achieving the goal.
