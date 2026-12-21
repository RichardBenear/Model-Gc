# Model Gc catalog audit | PR 217
21 December 2026 | Codex | RichardBenear/Model-Gc at 26340a91c7517e39eaba48078e8471ccf8c70ab1

## Decision
Keep the reorganization. The mandatory prior-work check finds GC137. Apply the retrieval fixes before relying on a negative search, especially for the origin of mass. No scientific results were re-scored or studies closed. No remote edits.

## What was verified
- The archive of explore/LOG.md has the identical Git blob as its pre-merge predecessor. HANDOFF.md has identical text after ignoring markdown link destinations. Both archive paths remain frozen. The new explore/LOG.md is a separate pre-run register. The legacy log has no GC161-163 entries, despite the wording in its replacement. Use the reports and catalog for that interval. Do not backdate registrations.
- The merged builder reported 327 rows and zero problems. Every listed report, plan, code and review path resolved in the tracked file inventory after removing display ellipses. This checks paths, not whether they identify the correct experiment. Three records have no report by design (29B, 146, 163F).
- Four searches found GC137 (graviton Poisson, uniform shear, shape cost, extensive). The roadmap documents when to reopen GC163F. GC137 bounds the measured effect in a particular construction. Its 0.4% is a central estimate consistent with zero. Avoid presenting this as proof of exactly zero for every regulator and volume.
- GC62 was the only missing integer in 1-163. Its paper-only analysis is in docs/EX-GC62_lambda4_counting.md. The archived log records closure on 29 November. The checker previously inspected results folders, which cannot detect this omission.
- Before corrections only 33 rows had questions and 11 had limitations. The 48 generic status messages covered 45 GC159 pieces, GC103, GC161 and GC162. The archived handoff says GC103 closure pending. GC159 inherits an open programme status. GC161 and GC162 have reports with closure unverified.
- GC08 missed its zero-padded code paths. GC159-P20 pointed at unrelated P2 code. GC163A-E omitted the local PLAN files and scripts. P23 and P24 findings described the measurements instead of their conclusions. The patch corrects these examples and indexes local scripts, limits GC159 code by stage and checks code and review links too.
- Baseline 'mass generation' found only GC160. 'lift rule' found only GC12. US spelling 'relabeling' returned nothing. The proposed revision finds P19, P20, P21, P25, P26 and GC160 for mass generation, GC08 for lift rule and GC141 for both spellings. Search still matches references in other rows. Always open the primary report.
- The corrected copy reports 328 rows, zero checker problems and passes 11 retrieval tests. It has 52 explicit questions and 30 limitations. This is a targeted audit of retrieval and selected scientific summaries. It does not certify all extracted findings, review associations, authors, dates or raw records. Number coverage does not guarantee coverage of every substage.

## Review and maintenance
The patch touches only tools/build_catalog.py, catalog/annotations.csv and the generated RESEARCH_CATALOG.csv. The included CSV is a preview. From a clean checkout at the audited commit with the patch and test script accessible, use the following, adjusting paths as needed.

    git apply --check catalog.patch
    git apply catalog.patch
    python tools/build_catalog.py --check
    python test_retrieval.py

The patch was checked against the clean Git index. Review the diff before committing. If the branch advances, merge the two source inputs and regenerate the CSV. Keep archives untouched.

Priorities for Claude and Codex
1. Add the retrieval tests to normal checks and give paper-only work an explicit index entry when created. GC62 is explicitly included in this patch.
2. If the catalog misses a known term, search report bodies and the archive before judging novelty. Include failed and deferred work. Add useful synonyms to the annotations at the time of review.
3. Update the live status summary beyond GC159. Keep the earlier mass, symmetry and dynamics evidence separated by construction. Qualify the roadmap's shear claim as consistent with zero within tested precision. Clarify the old log's coverage in the live documents only.
4. The checker is a structural aid. A new subfolder under an existing series can still be missed. Continue a human comparison of each proposal with the closest original evidence.
