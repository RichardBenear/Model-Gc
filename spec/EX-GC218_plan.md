# EX-GC218 exploratory plan

Catalog checked through GC217. GC103 and GC158 address wave propagation or coefficients, GC215 phase directions, GC216 conservative retention and GC217 size scaling under short-scale jitter. Here replace jitter with the first nonconstant eigenvector of the same graph Laplacian (least quadratic variation at fixed variance). This is a prepared initial displacement, no drive.

Reuse all 16 GC217 graphs, unit densities, detunings, solver, g=8 and sampling. Compare (A) energy/site 0.00082 against stored GC217 jitter and (B) fixed 0.60 radian RMS against g=0 with identical start. Report initial, late mean and sampled extrema for R, plus near and far agreement. Maintenance means late mean R >= .95 and sampled late minimum >= .90 on every graph. For B test recovery to those levels separately from retention within .05 of initial R (late mean). Inspect oscillations versus sustained recovery. These are descriptive thresholds.

Use t=100..200 at dt=.02. Repeat both nonlinear cases at .01 and extend .02 through 400 on seed zero each size. Flag late mean R differences above .01, norm/site error above 1e-7 or energy/site error above .001. Report any failures. No infinite-size inference.
