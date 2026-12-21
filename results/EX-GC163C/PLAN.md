# EX-GC163C | Separate preparation from readjustment

21 December 2026 · Exploratory · Freeze before calculating the missing arm. Local single numerical thread. Stop starting cases at 450 CPU seconds. No cloud run.

Use all six GC163B L4 draws. A = fixed Poisson, B = relax at zero strain once and freeze those coordinates, C = re-relax from the original Poisson draw at every strain. Import A and C from [GC163B](../EX-GC163B/records.json). Only B is new. Its zero-strain geometry must reproduce the GC159-P2d relaxed minimum volume per seed. Hold coordinate periods fixed. Recompute metric-dependent geometry, including adjacency, at both shear signs. Freezing coordinates does not freeze physical distances.

Use GC163B's exact trace convention for the second derivative of total log absolute determinant, the 01 uniform shear ±0.001 and the same antiperiodic Wilson operator. Weight absolute masses 0.3, 0.6, 0.9, 1.2 by 1, −2, 9/7, −2/7 for each sign separately. Average the two totals for the primary observable. Retain odd parts. No subtraction. Also recompute GC163A RMS shape response and fraction changing neighbours for B as secondary diagnostics.

Primary differences are B−A (preparation at fixed coordinates) and C−B (permitting readjustment given the same zero-strain arrangement). Report six paired differences, means and two-sided 97.5% Student intervals with five degrees of freedom for each, controlling the family at 5% by Bonferroni. Call a contribution resolved if its interval excludes zero. No equivalence from a null. Report opposing effects as such, without assigning causal percentages. Check that contrasts add back to the published C−A per seed within 1e−10. Report leave-one-out means as sensitivity.

Require positive volumes, complete reciprocal stars, relative box volume error below 1e−7, zero-strain minimum volume and independent shape-engine per-site volumes within 1e−7 absolute. Check seed 0 against direct log determinant centered differences at both full and half strain for each signed total (absolute error below 0.01). Flag either seed 0 primary contrast shifting by more than 0.01 on halving strain. Disclose failures before interpretation.

One small periodic volume, one shear channel, prescribed relaxation. No time evolution, infinite-volume inference, topology, claim of gravity or change of previous verdicts.
