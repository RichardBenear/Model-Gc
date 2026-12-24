"""EX-GC177 post hoc (after scoring): is the nonzero 'relaxed' coefficient a fixed-connectivity effect?
Recompute the Delaunay network of the sheared physical points at finite eps and compare the ensemble-mean
F(eps) - F(0) with the fixed-connectivity curvature prediction c eps^2 / 2.  -> results/EX-GC177/posthoc.json"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import itertools, json, sys
from pathlib import Path
import numpy as np
from scipy.spatial import Delaunay
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc177 as G  # noqa: E402
d = 4


def edges_phys(X, L, eps):
    A = G.sqrtM(eps); N = len(X); sh = np.array(list(itertools.product((-1, 0, 1), repeat=d)))
    Xt = (X[None] + L * sh[:, None]).reshape(-1, d); idx = np.tile(np.arange(N), len(sh)); off = np.repeat(sh, N, axis=0)
    keep = np.all((Xt > -G.PAD - 1) & (Xt < L + G.PAD + 1), axis=1); Xt, idx, off = Xt[keep], idx[keep], off[keep]
    home = np.all(off == 0, axis=1); S = Delaunay(Xt @ A.T).simplices; E = set()
    for a, b in itertools.combinations(range(d + 1), 2):
        u, v = S[:, a], S[:, b]
        for p, q in ((u, v), (v, u)):
            m = home[p]
            for i, j, o in zip(idx[p[m]], idx[q[m]], off[q[m]]):
                o = tuple(int(x) for x in o); key = (int(i), int(j), o) if (i, j, o) <= (j, i, tuple(-x for x in o)) else (int(j), int(i), tuple(-x for x in o))
                E.add(key)
    E = sorted(E); return np.array([e[0] for e in E]), np.array([e[1] for e in E]), np.array([e[2] for e in E])


def F(X, L, E, eps, rule):
    return 0.5 * G.logdet_pinned(G.hessian(X, L, *E, eps, rule)) / len(X)


out = {'L': 5, 'rows': []}
for s in range(8):
    X = G.points(5, s); E0 = G.edges(X, 5); row = dict(s=s)
    for eps in (0.1, 0.2):
        Ee = edges_phys(X, 5, eps); flips = len(set(zip(*[a.tolist() if a.ndim == 1 else [tuple(r) for r in a] for a in Ee])) ^ set(zip(*[a.tolist() if a.ndim == 1 else [tuple(r) for r in a] for a in E0])))
        for rule in ('relaxed', 'fixed'):
            row[f'{rule}_{eps}_recomputed'] = F(X, 5, Ee, eps, rule) - F(X, 5, E0, 0.0, rule)
            row[f'{rule}_{eps}_fixedconn'] = F(X, 5, E0, eps, rule) - F(X, 5, E0, 0.0, rule)
        row[f'edges_changed_{eps}'] = flips
    out['rows'].append(row); print(row, flush=True)
summ = {}
for k in out['rows'][0]:
    if k == 's': continue
    v = np.array([r[k] for r in out['rows']], float); summ[k] = dict(mean=float(v.mean()), se=float(v.std(ddof=1) / np.sqrt(len(v))))
out['summary'] = summ; print(json.dumps(summ, indent=1))
(Path(__file__).resolve().parents[1] / 'results/EX-GC177/posthoc.json').write_text(json.dumps(out, indent=1) + '\n')
