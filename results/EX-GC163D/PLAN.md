# EX-GC163D | Does the L4 excess scale with volume?

21 December 2026 · Codex · Exploratory · Frozen before measuring L6. This stage is L6 versus archived L4. L8 is conditional on a subsequent cost and evidence decision.

Use all six L6 GC159-P2d draws in order. Same 4D torus, physical spacing, uniform 01 strain ±0.001, fixed coordinate periods, antiperiodic Wilson operator, 150 corrected updates and signed GC163B masses. Compare A fixed Poisson, B relaxed once at zero strain then frozen in coordinates, C independently re-relaxed at each strain. Reuse B's flat determinant for C. Retain both mass signs and flavour totals. No subtractions before pairing. Use centered direct log absolute determinant differences for speed, with a block determinant reduction checked against ordinary full LU.

Primary observable: for each preparation, total even response U, excess density (U minus antiperiodic continuum total)/L^4. Use the P2c winding sum at R=32 with R=20 convergence check. Pairing leaves the continuum invariant. Compare with the six archived GC163B/C L4 traces. Use independent-size Welch intervals (95% individually) for density changes. Report the three density ratios descriptively, treating near-zero denominators as indeterminate. A significant decrease in magnitude toward zero supports dilution over this range. Two sizes cannot establish an asymptotic zero, a nonzero bulk coefficient or a graviton mass.

Secondary: report paired B−A and C−B in totals and per volume with 97.5% Student intervals across six draws at L6, as in C. Report signed 01 and RMS cell-shape derivatives as geometric diagnostics, using GC163A with L=6, no significance gate. No probe noise. Keep signed versus absolute effects separate.

Checks: require reciprocal complete geometry, positive volumes, total volume relative error <1e−7, relaxed zero-strain minimum volume matching P2d within 1e−7 and independent shape reconstruction volumes within 1e−7. On L6 seed 0 verify reduced vs full log determinants at flat B for all eight masses within 1e−8 per log. Repeat all three responses at half shear on seed 0, flag changes >0.01 in even totals. Require L4 seed 0 direct totals within 0.01 of archived full traces in all three preparations and continuum agreement within 1e−7 between winding cutoffs. Disclose any failures. Recheck unexpected results before interpretation.

Local checkpointed run. One determinant job at a time with up to five BLAS threads, one optional geometry worker. Stop starting production cases at 2.5 local core-hours. No cloud work. No prior scores or closures changed.
