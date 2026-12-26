"""EX-GC205, post hoc: the same scalar and the same points, but every cell is the true geodesic Voronoi cell of the sphere (bisectors are flat in central projection: neighbour at distance 2 R tan(theta/2)),
with proper volumes and proper link areas, both exact to first order in the curvature.  Paired differences from the cells of EX-GC203/205.  python src/exgc205_cells.py"""
import os; os.environ["OPENBLAS_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = "1"
import ctypes, json, math, subprocess, sys, time
from multiprocessing import Pool
import numpy as np
from scipy.spatial import ConvexHull
import exgc205 as G
from exgc205_score import IR
CPP = G.SRC / 'exgc205_star.cpp'


def lib():
    """adds the second moment of each facet about its foot"""
    s = CPP.read_text().replace('double* mom) {', 'double* mom, double* fm) {').replace('*mom += t[0]', 'double zz = 0, q4[4] = {0, 0, 0, 0}; for (int k = 2; k < 5; k++) for (int i = 0; i < 4; i++) { double v = c[k][i] - c[1][i]; zz += v * v; q4[i] += v; } for (int i = 0; i < 4; i++) zz += q4[i] * q4[i]; fm[F[a]] += t[1] * t[2] * t[3] / 6 * zz / 20;\n          *mom += t[0]')
    p = G.Path('/tmp/exgc205/star2.cpp'); p.parent.mkdir(exist_ok=True); so = p.with_suffix('.so')
    if __name__ == '__main__': p.write_text(s); subprocess.run(['g++', '-O3', '-march=native', '-shared', '-fPIC', str(p), '-o', str(so)], check=True)
    return ctypes.CDLL(str(so))


def star(Y):
    r2 = (Y * Y).sum(1); H = ConvexHull(Y / r2[:, None]); s, f = np.zeros(len(Y)), np.zeros(len(Y)); m = ctypes.c_double()
    if not (H.equations[:, 4] < -1e-9).all(): return s, f, np.inf, 0.
    x = -H.equations[:, :4] / H.equations[:, 4:] / 2; S = np.ascontiguousarray(H.simplices.astype(np.int32)); Y = np.ascontiguousarray(Y); v = ctypes.c_void_p; L2.facets(Y.ctypes.data_as(v), len(S), S.ctypes.data_as(v), s.ctypes.data_as(v), ctypes.byref(m), f.ctypes.data_as(v)); return s, f, 2 * np.sqrt((x * x).sum(1).max()), m.value


def one(a):
    s, n = a; t0 = time.process_time(); X = np.random.default_rng([205, 2, n, s]).normal(size=(n, 5)); X /= np.linalg.norm(X, axis=1)[:, None]; R = (3 * n / (8 * math.pi ** 2)) ** .25; w = np.zeros((n, n)); V = np.zeros(n)
    for i in range(n):
        J, D, r, _ = G.near(X, i, -R); rc = 2.6; g = 2 * R * np.tan(np.minimum(r / (2 * R), 1.5)); Y = D * (g / np.maximum(r, 1e-300))[:, None]
        while True:
            k = np.flatnonzero((r > 1e-9) & (g < rc)); q, f, need, m = star(Y[k]) if len(k) > 5 else (0, 0, np.inf, 0)
            if need <= rc: break
            rc = min(need + 1e-9, 1.4 * rc)
        h2 = (g[k] / 2) ** 2 / R ** 2; area = np.where(q > 0, q * (1 + h2) ** -1.5 * np.exp(-2 * f / np.where(q > 0, q, 1) / R ** 2), 0.); w[i, J[k]] = area / r[k]; v = q @ g[k] / 8; V[i] = v * math.exp(-2.5 * m / v / R ** 2)
    asym = float(np.abs(w - w.T).max()); w = (w + w.T) / 2; K0 = np.diag(w.sum(1)) - w; o = [-np.log(np.diag(np.linalg.cholesky(K0 + np.diag(m * m * V)))).sum() for m in G.MASS]; return n, s, [*o, np.log(V).sum()], V.sum() / n, asym, time.process_time() - t0


L2 = lib()
if __name__ == '__main__':
    todo = [(s, n) for n, c in ((384, 160), (768, 80), (1536, 40), (3072, 20)) for s in range(c)]; todo.sort(key=lambda t: -t[1])
    with Pool(4) as P: Rr = [r for r in P.imap_unordered(one, todo, chunksize=1) if not print(r[0], r[1], round(r[5], 1), file=sys.stderr, flush=True)]
    Z = np.load(G.OUT / 'sphere.npz'); ns, dm, de, vol = [], [], [], []
    for n in (384, 768, 1536, 3072):
        rec = {int(r[0]): r[1:5] for r in Z[f'n{n}']}; q = [r for r in Rr if r[0] == n]; D = np.array([np.array(r[2]) - rec[r[1]] for r in q]); D = np.hstack([D, D[:, :3] + .5 * D[:, 3:]]); ns.append(n); dm.append(D.mean(0)); de.append(D.std(0, ddof=1) / len(D) ** .5); vol.append(float(np.mean([r[3] for r in q])))
    ns, dm, de = np.array(ns, float), np.array(dm), np.array(de); o = dict(core_h=sum(r[5] for r in Rr) / 3600, volume_over_n=vol, asymmetry=max(r[4] for r in Rr), shift_kappa={})
    for j, k in enumerate(['K .2', 'K .6', 'K 1.2', 'ln V', 'half .2', 'half .6', 'half 1.2']):
        r = []
        for p in (2, 3): A = np.stack([ns ** ((1 - i) / 2) for i in range(p)], 1) / de[:, j:j + 1]; C = np.linalg.inv(A.T @ A); r += [float((C @ A.T @ (dm[:, j] / de[:, j]))[0] / IR), float(C[0, 0] ** .5 / IR)]
        o['shift_kappa'][k] = r
    (G.OUT / 'cells_posthoc.json').write_text(json.dumps(o, indent=1) + '\n'); print(json.dumps(o, indent=1))
