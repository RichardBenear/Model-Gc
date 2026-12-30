# EX-GC236 | Can correlations reconstruct the geometry of the phase network?

2026-12-30 · Codex · EXPLORATORY · Richard authorized GC236. Cap 1 core-hour, serial.

## Prior-work check

- Question — Can a decoder given only repeated phase measurements on anonymous sites recover the hidden spatial layout?
- Searches run — python tools/build_catalog.py --search with entanglement, phase, correlation, reconstruction, relational and mutual information. Also searched reports, plans, docs and archive for mutual information and reconstruction of geometry.
- GC32A found identical static states can support distinct propagation cones. GC39A obtained a surface response instead of the required Jacobson scaling. GC159 relational hopping linked correlations to graph changes without enforcing stationarity. GC181 measured entropy across supplied cuts. GC217 measured order using known shells. GC222 decoded excitation direction. GC223 recovered waves given phase bits.
- New — Blind inverse geometry on the classical GC217 network, including a direct comparison with information that discards correlation sign. Existing records partly suffice for model and checks but lack repeated full-site samples.
- Decision — If geometry is recoverable, distinguish a state-dependent ruler from reconstruction of fixed wiring. Otherwise restrict claims to local or transient information. Discovery, run.

## Design before data

Use GC217 clipped 4D graphs, N=128 and 256, seeds 0..3 at each size. Geometry is supplied only to the generator and scorer. Hold graph and detuning fixed. Evolve g=8 from unit amplitudes and independent uniform phases in [-.05,.05] without graph-dependent rescaling. Use 2048 independent starts per graph at t=0, .35 and 1.4. This tests repeated preparations, not a single static state. Randomize site labels. No positions, graph, dimension, energy or site offsets enter decoding.

Primary at .35 (near a quarter cycle for typical graph eigenvalue one). Center phases on each site's ensemble mean and compute signed Pearson correlations. Compare absolute Pearson and empirical binary mutual information of above/below median phase. No fitted distance map. For each similarity matrix zero its diagonal and center across sites on both axes. Estimate dimension by largest descending gap among leading 1..8 eigenvalues. Embed using that many leading orthonormal vectors. Also report fixed four-axis embedding as a diagnostic only. Local score is recall of true ten nearest Euclidean neighbors from ten most similar sites. Global score is Spearman correlation of all distinct pair distances with reconstructed distances. Check error after fitting one overall scale. Compare correlations to graph contacts to identify wiring effects.

Exploratory target at each size, met jointly on at least 3/4 graphs per size — local recall >= .35, global rank >= .65, dimension 4. Report components separately. Controls — initial data, permuted site correspondence, ideal centered Euclidean Gram matrix, half-sample sensitivity and later observation. Check timestep halving on one graph and conservation. Graphs are replicates, not site pairs. No quantum, gravity or spontaneous dimensionality inference.
