# EX-GC236 — Can phase correlations reconstruct spatial geometry?

2026-12-30 · ChatGPT/Codex · EXPLORATORY · [Original plan](../../spec/EX-GC236_plan.md) at ac7936c · [Log](../../explore/LOG.md)

**Yes for approximate neighborhoods and a useful relative map.** On four fresh 256-site networks, phase measurements alone identified a median 54% of the true ten closest sites (chance 3.9%). Building a map through those inferred neighbors gave a median distance-rank correlation of 0.802. Scrambling the connections while preserving the number at every site reduced it to 0.024. The signal follows the network's wiring. The sites already occupied a four-dimensional Euclidean box when the network was constructed.

## What was hidden

We used GC217's clipped Voronoi contacts, fixed site detunings, mean-degree normalized Laplacian L and classical dynamics
`i dz/dt = Lz + [epsilon + 8(|z|^2-1)]z`.
Each graph had 2,048 independent starts at unit magnitude with phases uniform on [-0.05,0.05]. Unlike GC217, we did not rescale the starts using edge energy. No common wave or spatial profile was imposed. Each column is one preparation measured at a common model time. This requires repeated access to the same identifiable constituents. It is much more information than a snapshot of one universe.

The decoder received randomly reordered rows of phases, with neither coordinates nor edges, detunings, physical scale or dimension. Pearson correlations across preparations remove site-specific mean phases. Angles remained away from the wrap boundary. For each site we selected its ten most correlated partners. The scorer replayed the hidden positions to measure how many belonged to the actual ten nearest. Direct contacts are a different, larger set.

## Original experiment

The first map takes the leading orthonormal eigenvectors of the signed correlation matrix after zeroing its diagonal and double centering. The largest successive eigenvalue drop among positions 1 through 8 chooses the coordinate count. Global agreement is Spearman correlation of all pairwise Euclidean distances with the hidden distances. A value of one means perfect ordering. It is not a percentage of distances measured correctly. Results are medians over four independently generated graphs per size. Site pairs are not independent replicates.

| Measurement at t = 0.35 | Recall 128 / 256 | Distance rank 128 / 256 | Correct dimension out of eight |
|---|---:|---:|---:|
| Signed phase correlation | .559 / .541 | .565 / .430 | 8 |
| Absolute correlation | .559 / .541 | .531 / .392 | 8 |
| Binary mutual information | .529 / .509 | .193 / .112 | 2 |
| Initial signed control | .071 / .037 | −.015 / −.007 | 0 |
| Shuffled correspondence | .086 / .043 | .002 / −.007 | 8 |
| Later signed measurement, t = 1.4 | .217 / .199 | .159 / .147 | 1 |

The planned joint target was recall at least .35, rank at least .65 and dimension four on three of four networks at each size. **Original result — zero of eight joint hits.** All passed locality and dimension, none passed distance rank. Shuffling labels preserves eigenvalues, hence the unchanged dimension count. Half samples retained four directions in 15/16 cases. Later measurements on unchanged networks lost much of the information accessible to this decoder. A change of inferred distance could therefore arise from dynamics alone.

For the information comparison we split each site's phases at its median and computed empirical Shannon mutual information of the resulting balanced bits. This retains local structure but discards sign and amplitude detail. The comparison does not isolate those losses separately. It tests neither quantum entanglement nor a specific logarithmic distance law. A decreasing conversion of information to distance would preserve the nearest-neighbor ranking up to ties.

## Why the second map works better

After inspecting the primary results we logged a diagnostic at 0fd15a5. Direct correlations are strongest at short range. We joined two sites if either listed the other in its first ten. For adjacency A and degree matrix D we diagonalized D^(-1/2) A D^(-1/2), dropped the constant random-walk direction and converted the remaining vectors to random-walk coordinates by multiplying by D^(-1/2). The same gap rule selected dimension. This lets sequences of local contacts inform distant separations.

On the original eight graphs this method gave ranks .732–.837. Supplying the actual edges to this second algorithm as a separate benchmark gave .891–.925. On two additional 128-site graphs each in dimensions 2, 3 and 5 the direct method chose respectively (1,3), (5,3), (6,5). The neighbor method chose (5,7), (5,6), (5,5). Neither is a reliable general dimension estimator. The four directions in GC217 refer to its supplied Euclidean geometry, not three space directions and a time direction.

## Fresh networks after fixing the second method

The method and transfer script were committed at be8eb35 before evaluating seeds 4–7. Each matched control made five accepted degree-preserving edge swaps per edge, then repeated the evolution with identical starts and detunings. The control keeps the original positions for scoring. This extension remains exploratory and does not change the original outcome.

| Sites and wiring | Local recall | Direct contact fraction | Direct rank | Neighbor map rank | Relative distance error | Joint hits, neighbor map |
|---|---:|---:|---:|---:|---:|---:|
| 128 geometric | .559 | .914 | .562 | .714 | .228 | 1/4 |
| 128 scrambled | .083 | .691 | .060 | .059 | .526 | 0/4 |
| 256 geometric | .541 | .915 | .450 | .802 | .186 | 4/4 |
| 256 scrambled | .039 | .748 | −.003 | .024 | .492 | 0/4 |

Relative error is the norm of the distance residual divided by the norm of the true distances after fitting one global scale for scoring only. The fresh geometric ranks were .696, .769, .699, .730 and .786, .796, .809, .841. All eight cleared the distance threshold. On smaller networks the inferred dimensions were 5, 4, 5, 3. Median absolute scrambled ranks were .059 and .032. The controls still found many direct contacts even when those contacts no longer reflected distance. This distinguishes sensitivity to interaction partners from sensitivity to the hidden embedding.

## Interpretation for CVM

Philpot's relational-separation proposal motivated asking whether stronger statistical dependence tracks proximity. Here proximity is best read collectively through intermediate neighbors. The experiments reconstruct aspects of a geometry that helped generate the dynamics. They cannot fix an absolute length, establish curvature, derive gravity or show that geometry originates in correlations. GC209 asked how a fixed population can mimic expansion, and GC210 found that ring entropy missed a change of stress. Those results caution against equating a single correlation measure with a physical ruler. GC32A's distinction between state and propagation remains important. Before interpreting any apparent contraction near matter as physical, require an independent travel-time or propagation measurement and a control for observation time. GC226's result for the static phase source is unchanged.

## Reproduction and checks

Run from the repository root with Python, NumPy and SciPy in this order.

- [Primary](../../src/exgc236.py) — python src/exgc236.py → [records](records.json)
- [Diagnostic](../../src/exgc236_controls.py) — python src/exgc236_controls.py → [diagnostic](diagnostic.json)
- [Fresh seeds](../../src/exgc236_transfer.py) — python src/exgc236_transfer.py → [transfer](transfer.json)

All use [GC217](../../src/exgc217.py). The primary checks recover ideal centered Gram distances to 1e-10 with eigenvalue scaling. Exact kinetic and onsite substeps with symmetric splitting used step .025. Worst primary per-site norm and energy changes through time 1.4 were below 3.8e-13 and 1.18e-5. Halving the step on the first graph changed early rank from .58280 to .58236 and recall from .54688 to .54609. In half-sample and permuted rows drift refers to the parent ensemble. The JSON field rho4 is diagnostic only. The study used about 33 CPU seconds for the three scripts.
