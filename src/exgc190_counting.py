"""EX-GC190 exact counting check (seconds).  CVM project, our construction.
(C) 1+1 CDT strip between slices of l1 and l2 edges: number of gluings C(l1+l2, l1) (open strip; periodic slices add an
    l-polynomial prefactor that does not change the leading d^2 coefficient).  Fit ln count at fixed n = l1 + l2 as a
    quadratic in d = l1 - l2 over |d| <= n/5 and compare the coefficient with -1/(2n).
(P) Poisson counting: probability of N points in region R is e^{-rho V} (rho V)^N / N!, a function of V(R) only
    (checked numerically by sprinkling two equal-area 2D regions of different shape and comparing count histograms).
python src/exgc190_counting.py -> results/EX-GC190/EX-GC190_counting.json"""
import json
from math import lgamma
from pathlib import Path
import numpy as np
lnC = lambda n, k: lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1)
out = dict(C=[], P={})
for n in (40, 80, 160, 320, 640):
    ds = np.arange(-(n // 5) + ((n // 5) % 2), n // 5 + 1, 2)          # d has the parity of n
    y = np.array([lnC(n, (n + d) // 2) for d in ds]); c2 = np.polyfit(ds, y, 2)[0]
    out['C'].append(dict(n=n, coef_d2=float(c2), target=-1 / (2 * n), ratio=float(c2 * (-2 * n))))
out['C_F3'] = dict(n=40, d=10, ln_ratio=float(lnC(40, 20) - lnC(40, 25)), ratio=float(np.exp(lnC(40, 20) - lnC(40, 25))))
rng = np.random.default_rng(20261225); rho, trials = 50.0, 20000
# region A: unit square; region B: 4 x 1/4 rectangle (same area); count points of a density-rho sprinkling of a big box
def counts(w, h):
    N = rng.poisson(rho * 16, trials); res = np.empty(trials, int)
    for t in range(trials):
        x = rng.random((N[t], 2)) * 4; res[t] = np.sum((x[:, 0] < w) & (x[:, 1] < h))
    return res
a, b = counts(1.0, 1.0), counts(4.0, 0.25)
out['P'] = dict(mean_square=float(a.mean()), mean_strip=float(b.mean()), var_square=float(a.var()), var_strip=float(b.var()),
                expected=rho, ks_like_maxdiff=float(np.max(np.abs(np.cumsum(np.bincount(a, minlength=120)[:120]) - np.cumsum(np.bincount(b, minlength=120)[:120]))) / trials))
Path('results/EX-GC190').mkdir(parents=True, exist_ok=True)
Path('results/EX-GC190/EX-GC190_counting.json').write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1))
