"""EX-GC205: is a point added where nothing happens idle?  Real scalar field on random points at density 1, cells as in EX-GC203 (each cell is the flat Voronoi cell in its own exact normal
coordinates; link areas averaged over the two ends).  F_K = -(1/2) ln det K, S = sum ln V; weight = F_K + alpha S + c N (alpha = 1/2: usual scaling).
flat    remove points one at a time from a periodic flat box: change of F_K against change of S -> alpha that makes a point idle whatever the size of its cell
sphere  n uniform points on the 4-sphere of volume n: mean of F_K and S against n -> response to curvature (kappa), without ripples
python src/exgc205.py run <stop core-h> | test"""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS'): os.environ.setdefault(_k, '1')
import ctypes, itertools, json, math, platform, subprocess, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np
from scipy.spatial import ConvexHull
SRC = Path(__file__).resolve().parent; OUT = SRC.parent / 'results/EX-GC205'; MASS = (.2, .6, 1.2); d = 4; RC = 3.4
SH = np.array(list(itertools.product((-1, 0, 1), repeat=4)), float)


def lib():
    so = Path('/tmp/exgc205/star.so')
    if not so.exists() or so.stat().st_mtime < (SRC / 'exgc205_star.cpp').stat().st_mtime: so.parent.mkdir(exist_ok=True); t = so.with_suffix(f'.{os.getpid()}'); subprocess.run(['g++', '-O3', '-march=native', '-shared', '-fPIC', str(SRC / 'exgc205_star.cpp'), '-o', str(t)], check=True); t.rename(so)
    return ctypes.CDLL(str(so))


def star(Y):
    """Y = neighbours in normal coordinates of the centre -> facet volume towards each (0 if not a neighbour).  Hull of the inverted points = dual of the cell."""
    r2 = (Y * Y).sum(1); H = ConvexHull(Y / r2[:, None]); s = np.zeros(len(Y)); m = ctypes.c_double()
    if not (H.equations[:, 4] < -1e-9).all(): return s, np.inf, 0.                   # cell still open: more neighbours needed
    x = -H.equations[:, :4] / H.equations[:, 4:] / 2
    S = H.simplices.astype(np.int32); LIB.facets(np.ascontiguousarray(Y).ctypes.data_as(ctypes.c_void_p), len(S), np.ascontiguousarray(S).ctypes.data_as(ctypes.c_void_p), s.ctypes.data_as(ctypes.c_void_p), ctypes.byref(m)); return s, 2 * np.sqrt((x * x).sum(1).max()), m.value


def near(X, i, geo):
    """rows j and normal coordinates around X[i]; flat box of side geo > 0, or sphere of radius -geo"""
    if geo > 0:
        D = X - X[i]; D -= geo * np.rint(D / geo); D = (D[:, None] + geo * SH).reshape(-1, 4) if geo < 2 * RC else D; J = np.repeat(np.arange(len(X)), len(SH)) if geo < 2 * RC else np.arange(len(X)); r = np.sqrt((D * D).sum(1)); return J, D, r, geo
    R = -geo; c = np.clip(X @ X[i], -1, 1); T = X - c[:, None] * X[i]; n = np.sqrt((T * T).sum(1)); th = np.arctan2(n, c); th[i] = 0; n[i] = 1; a = X[i].copy(); a[-1] += math.copysign(1, a[-1]); B = np.eye(5)[:4] - np.outer(a[:4], a) * 2 / (a @ a); return np.arange(len(X)), (T @ B.T) * (R * th / n)[:, None], R * th, math.pi * R


def cell(X, i, geo):
    J, D, r, _ = near(X, i, geo); rc = 2.6
    while True:
        k = np.flatnonzero((r > 1e-9) & (r < rc)); s, need, m = star(D[k])
        if need <= rc or (rc > r.max() and need < np.inf): return J[k], s, r[k], m
        rc = min(need + 1e-9, 1.4 * rc)


def matrices(X, geo, idx=None, M=None, Q=None):
    n = len(X); M = np.zeros((n, n)) if M is None else M; Q = np.zeros((n, n)) if Q is None else Q
    for i in range(n) if idx is None else idx: J, s, l, _ = cell(X, i, geo); M[i] = np.bincount(J, s / l, n); Q[i] = np.bincount(J, s * l, n)
    return M, Q


def weights(M, Q):
    """[F_K at each mass ..., sum ln V]"""
    n = len(M); w = (M + M.T) / 2; V = (Q + Q.T).sum(1) / (4 * d); K0 = -w; K0[np.diag_indices(n)] += w.sum(1); o = []
    for m in MASS: A = K0.copy(); A[np.diag_indices(n)] += m * m * V; o.append(-np.log(np.diag(np.linalg.cholesky(A))).sum())
    return np.array(o + [np.log(V).sum()]), V


def flat(seed, L=4., n=256, drops=24):
    r = np.random.default_rng([205, 1, seed]); X = r.random((n, 4)) * L; M, Q = matrices(X, L); W, V = weights(M, Q); o = []
    for p in r.choice(n, drops, replace=False):
        k = np.delete(np.arange(n), p); nb = np.flatnonzero((M[p] + M[:, p])[k]); M1, Q1 = matrices(X[k], L, nb, M[np.ix_(k, k)].copy(), Q[np.ix_(k, k)].copy()); W1, _ = weights(M1, Q1); o.append([float(V[p]), *(W - W1)])
    m2 = [(c := cell(X, i, L))[3] / (c[1] @ c[2] / 8) for i in r.choice(n, 64, replace=False)]
    return dict(kind='flat', m2=float(np.mean(m2)), seed=seed, n=n, L=L, W=W.tolist(), vol=float(V.sum()), drops=o)


def sphere(seed, n):
    r = np.random.default_rng([205, 2, n, seed]); X = r.normal(size=(n, 5)); X /= np.linalg.norm(X, axis=1)[:, None]; W, V = weights(*matrices(X, -(3 * n / (8 * math.pi ** 2)) ** .25)); return dict(kind='sphere', seed=seed, n=n, W=W.tolist(), vol=float(V.sum()))


LIB = lib()


def job(a):
    t = time.process_time()
    try: r = flat(a[1]) if a[0] == 'flat' else sphere(a[1], a[2])
    except Exception as e: r = dict(kind=a[0], seed=a[1], n=a[-1], error=repr(e))
    r['cpu'] = time.process_time() - t; return r


def test():
    """flat cells against the separate construction of EX-GC204; removal by local rebuild against a full rebuild"""
    import exgc204 as G
    X = G.points(4., 3); s = G.Net(X, 4.); M, Q = matrices(X, 4.); w = (M + M.T) / 2; W = np.zeros_like(w); i, j = s.link.T; np.add.at(W, (i, j), s.w1); np.add.at(W, (j, i), s.w1); V = weights(M, Q)[1]; print('link weights', abs(w - W).max(), 'volumes', abs(V - s.V).max(), 'antisymmetry', abs(M - M.T).max())
    t = time.process_time(); a = flat(0, drops=2); print('flat %.1f s' % (time.process_time() - t)); r = np.random.default_rng([205, 1, 0]); X = r.random((256, 4)) * 4; p = r.choice(256, 2, replace=False); print('removal, full rebuild:', [abs(np.array(a['W']) - weights(*matrices(np.delete(X, q, 0), 4.))[0] - np.array(b[1:])).max() for q, b in zip(p, a['drops'])])
    for n in (100, 400, 1600): t = time.process_time(); b = sphere(0, n); print('sphere', n, 'time %.2f s' % (time.process_time() - t), 'flat-cell volume / n', b['vol'] / n)


def run(stop):
    """sizes share the vertices equally; tasks are interleaved so that an early stop leaves the design balanced"""
    NS = [96, 192, 384, 768, 1536, 3072]; OUT.mkdir(parents=True, exist_ok=True); todo = [(k / 100, ('flat', k)) for k in range(100)] + [((k + .5) * n / 330000, ('sphere', k, n)) for n in NS for k in range(330000 // n)]; todo = [t for _, t in sorted(todo)]
    used = 0.; t0 = time.time(); W = int(os.environ.get('MODELG_WORKERS', 4)); R = []
    with Pool(W) as P:
        for r in P.imap(job, todo, chunksize=1):
            R.append(r); used += r['cpu'] / 3600
            if used > stop: P.terminate(); break
    bad = [r for r in R if 'error' in r]; print('tasks', len(R), 'of', len(todo), 'failed', len(bad), bad[:2], 'core-h %.3f' % used, 'wall %.0f s' % (time.time() - t0))
    m = dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__, core_h=used, masses=MASS, failed=bad); (OUT / 'flat.json').write_text(json.dumps(dict(meta=m, runs=[r for r in R if r['kind'] == 'flat' and 'error' not in r])) + '\n')
    np.savez_compressed(OUT / 'sphere.npz', **{f'n{n}': np.array([[r['seed'], *r['W'], r['vol']] for r in R if r['kind'] == 'sphere' and r['n'] == n and 'error' not in r]) for n in NS})


if __name__ == '__main__': test() if sys.argv[1] == 'test' else run(float(sys.argv[2]))
