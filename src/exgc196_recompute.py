"""EX-GC196 separate recompute.  (a) engine check: own geodesic lengths (Clairaut-type shooting via solve_ivp on the geodesic
equation), own periodic mesh (3x3 tiling, centroid rule), naive one-at-a-time flips, dense eigenvalues; compared with
src/exgc196.py on small networks (only the comparison imports it).  (b) statistics: coefficients fitted on one half of
the pairs and applied to the other, bootstrap errors, and an extrapolation without the smallest network.
python src/exgc196_recompute.py engine | stats"""
import json, sys
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root
from scipy.spatial import Delaunay
D = Path('results/EX-GC196')
def glen(p, q, eps, k):
    """boundary-value geodesic: x'' = -phi_x (x'^2 - y'^2), y'' = -2 phi_x x' y' (affine parameter 0..1); length = speed"""
    if eps == 0: return float(np.hypot(*(q - p)))
    f = lambda t, z: [z[2], z[3], eps * k * np.sin(k * z[0]) * (z[2] ** 2 - z[3] ** 2), 2 * eps * k * np.sin(k * z[0]) * z[2] * z[3]]
    sh = lambda v: solve_ivp(f, (0, 1), [*p, *v], rtol=1e-9, atol=1e-11).y[:2, -1] - q
    v = root(sh, q - p, tol=1e-9).x; return float(np.exp(eps * np.cos(k * p[0])) * np.hypot(*v))
def cot(a, b, c): s = (a + b + c) / 2; return (b * b + c * c - a * a) / (4 * np.sqrt(max(s * (s - a) * (s - b) * (s - c), 1e-300)))     # angle opposite a
def W(P, B, eps, n):
    N = len(P); k = 2 * np.pi * n / B; Q = np.vstack([P + np.array([a, b]) * B for a in (-1, 0, 1) for b in (-1, 0, 1)]); T = [t for t in Delaunay(Q).simplices if (0 <= Q[t].mean(0)).all() and (Q[t].mean(0) < B).all()]
    tri = [[(int(v % N), Q[v]) for v in t] for t in T]; assert len(tri) == 2 * N; memo = {}
    def L(a, b):
        key = tuple(np.round(np.r_[a[1] % B, (b[1] - a[1])], 9)); 
        if key not in memo: memo[key] = glen(a[1], b[1], eps, k)
        return memo[key]
    def corner(t, c): return cot(L(t[(c + 1) % 3], t[(c + 2) % 3]), L(t[(c + 2) % 3], t[c]), L(t[c], t[(c + 1) % 3]))
    while True:
        E = {}
        for ti, t in enumerate(tri):
            for c in range(3): E.setdefault(frozenset((t[(c + 1) % 3][0], t[(c + 2) % 3][0])), []).append((ti, c, corner(t, c)))
        w = {e: .5 * (v[0][2] + v[1][2]) for e, v in E.items()}; best = None
        for e in sorted((e for e in w if w[e] < -1e-12), key=lambda e: w[e]):
            (t1, c1, _), (t2, c2, _) = E[e]; a, p, q = tri[t1][c1], tri[t1][(c1 + 1) % 3], tri[t1][(c1 + 2) % 3]; b0 = tri[t2][c2]; p2 = [v for v in tri[t2] if v[0] == p[0]][0]; b = (b0[0], b0[1] - p2[1] + p[1])
            n1, n2 = [a, p, b], [a, b, q]
            if .5 * (corner(n1, 1) + corner(n2, 2)) > w[e]: best = (t1, t2, n1, n2); break
        if not best: break
        tri[best[0]], tri[best[1]] = best[2], best[3]
    K = np.zeros((N, N))
    for e, x in w.items(): i, j = tuple(e); x = max(x, 0); K[i, j] -= x; K[j, i] -= x; K[i, i] += x; K[j, j] += x
    return .5 * (np.log(np.linalg.eigvalsh(K)[1:]).sum() - np.log(N))
def engine(s):
    import exgc196 as m
    N, eps, n = ((120, .5, 1), (120, .8, 1), (150, .8, 2), (150, .5, 1))[s % 4]; u = np.random.default_rng([4, s]).random((N, 2)); r = []
    for e in (0, eps): P, B = m.points(u, e, n); r.append((W(P, B, e, n), m.observables(P, B, e, n)[0][0]))
    return dict(N=N, eps=eps, n=n, flips=m.intrinsic(*m.points(u, eps, n), eps, n)[5], dW_recompute=r[1][0] - r[0][0], dW_main=r[1][1] - r[0][1], flat_diff=r[0][0] - r[0][1])
if __name__ == '__main__':
    if sys.argv[1] == 'engine':
        from multiprocessing import Pool
        with Pool(4) as p: res = p.map(engine, range(8), chunksize=1)
        for r in res: print(r)
        (D / 'EX-GC196_recompute_engine.json').write_text(json.dumps(res, indent=1))
    else:
        rng = np.random.default_rng(5); out = {}
        for arm in ('R1', 'R2', 'R3', 'R4'):
            pts = []
            for f in sorted(D.glob(f'{arm}_N*.npz'), key=lambda f: int(f.stem.split('N')[1])):
                z = np.load(f); d = z['d'].astype(float); m = json.loads(str(z['meta'])); T = -np.pi * m['n'] ** 2 * m['eps'] ** 2 / 12; h = len(d) // 2; r = np.empty(len(d))
                for a, b in ((slice(0, h), slice(h, None)), (slice(h, None), slice(0, h))): c = np.linalg.lstsq(np.c_[np.ones(len(d[a])), d[a][:, 1:]], d[a][:, 0], rcond=None)[0][1:]; r[b] = d[b][:, 0] - d[b][:, 1:] @ c
                bs = np.array([r[rng.integers(0, len(r), len(r))].mean() for _ in range(400)]) / T; pts.append((m['N'], r.mean() / T, bs.std()))
            q = [p for p in pts if p[0] >= 1000]; ex = None
            if len(q) > 2: c, V = np.polyfit([1 / p[0] for p in q], [p[1] for p in q], 1, w=[1 / p[2] for p in q], cov='unscaled'); ex = [c[1], V[1, 1] ** .5]
            out[arm] = dict(points=pts, extrapolated_without_500=ex); print(arm, np.round(pts, 4).tolist(), ex)
        (D / 'EX-GC196_recompute_stats.json').write_text(json.dumps(out, indent=1))
