# Exploratory log — Model Gc (from 2026-12-22)

The entries up to 2026-12-21 are in [`archive/explore_LOG_to_2026-12-21.md`](../archive/explore_LOG_to_2026-12-21.md)
(frozen). It has no rows for EX-GC161-163 (Codex, 2026-12-21); use their reports and the catalog. Results now live in the study notes and in [`RESEARCH_CATALOG.csv`](../RESEARCH_CATALOG.csv); this log only
records the pre-run facts the protocol requires.

One row per exploration, written **before** it runs (RESEARCH_PROTOCOL.md, exploratory track). Keep each cell short
and link the plan. The prior-work column is required (see the prior-work rule in `AGENTS.md` and `CLAUDE.md`).

| Date | ID | Question (one line) and plan link | Prior work and class | Who | Cap | PI go-ahead (quote, time) | Outcome (one line, note link) |
|---|---|---|---|---|---|---|---|
| 2026-12-22 | EX-GC164 | Does the signed counted vacuum pick a twist on an internal ring that gives fermions a mass (Heim/Hosotani screen)? [plan](../spec/EX-GC164_plan.md) | P20, P25, GC160/P26, GC07, GC97-101; discovery (screen); none of holonomy/Kaluza/Hosotani found | Claude | 0.5 cloud core-h | "I'm inclined to have you run the quick desk screen first ... Compute cap of 0.5 core-hour." (2026-12-22 00:36 UTC) | Paired vacuum picks the massive twist on every ring; mass falls universally only with weight N; ~0.03 core-h ([note](../results/EX-GC164/EX-GC164_note.md)) PI CLOSED 2026-12-22 (02:56 UTC, "close 164, 165, 166") |
| 2026-12-22 | EX-GC165 | Can fermions trapped where the ring twist is reversed hold themselves together (vacuum-made bag)? [plan](../spec/EX-GC165_plan.md) | GC39B, GC97/100, GC12-14/75-96, P20, EX-GC164; discovery (screen) | Claude | 0.5 cloud core-h | "Go ahead with the GC165 test" (2026-12-22 01:06 UTC) | Fragile yes: 8 trapped fermions bind 3.8% on the 16-site ring; stiffness sign fails on small rings; ~0.42 core-h ([note](../results/EX-GC165/EX-GC165_note.md)) PI CLOSED 2026-12-22 (02:56 UTC, "close 164, 165, 166") |
| 2026-12-22 | EX-GC166 | Does the EX-GC165 bag survive heavier regulators and an exact wall energy? [plan](../spec/EX-GC166_plan.md) | EX-GC165, EX-GC164, GC39B, GC97/100, P20; extension | Claude | 1 cloud core-h | "go ahead with the next steps" (2026-12-22 02:01 UTC) | Done ~0.45 core-h: n16 bag survives exact walls (8 bind 3.8%); n4/8 vacuum flips to twist 0 with heavy regulators (no bag). [note](../results/EX-GC166/EX-GC166_note.md) PI CLOSED 2026-12-22 (02:56 UTC, "close 164, 165, 166") |
| 2026-12-22 | EX-GC167 | Is the GC166 bag still bound when computed fully in spherical geometry with a free radial profile? [plan](../spec/EX-GC167_plan.md) | EX-GC166, EX-GC165, EX-GC164, GC39B; extension (robustness) | Claude | 0.7 cloud core-h | "Go ahead with the merged / exact-cylinder plan and you can use 0.7 c-hrs" (2026-12-22 15:20 UTC) | |
