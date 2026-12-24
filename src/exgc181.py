"""EX-GC181 (exploratory desk): is the PHYSICAL (no PV) vacuum entanglement per unit area isotropic and self-averaging
on a random (Poisson-Delaunay) spatial substrate? Contrast: the regular cubic grid (GC38A found its cutoff part depends
on the cut orientation).
Field: one positive-norm massive scalar (Gaussian ground state). Random substrate: Poisson points (density 1) in a ball
of radius R; P1 finite elements on the Delaunay tetrahedra: stiffness K, lumped mass M (tet volume / 4 per vertex);
H = 1/2 pi^T M^-1 pi + 1/2 phi^T (K + m^2 M) phi. Cubic grid: unit grid points in the same ball, 7-point Laplacian
(graph Laplacian, unit masses). Natural (Neumann) boundary in both. Entropy of the half-ball n.x < 0 for cut normals
[100], [110], [111] (all cuts through the centre have area pi R^2 and the same rim). Site-local rescaling leaves the
entropy unchanged, so W = M^-1/2 (K + m^2 M) M^-1/2, X = W^-1/2 / 2, P = W^1/2 / 2, S from the eigenvalues of
sqrt(X_A P_A). CVM project, our construction.
python src/exgc181.py run  -> results/EX-GC181/EX-GC181_results.json"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ[k] = os.environ.get('GC181_THREADS', '1')
import sys, json, time, itertools
from pathlib import Path
import numpy as np
from scipy.spatial import Delaunay
NORMALS = {'100': np.array([1, 0, 0.]), '110': np.array([1, 1, 0.]) / np.sqrt(2), '111': np.ones(3) / np.sqrt(3)}

def random_ball(R, seed):
    rng = np.random.default_rng(seed); n = rng.poisson(4 / 3 * np.pi * R ** 3)
    x = rng.normal(size=(n, 3)); x *= (R * rng.random(n) ** (1 / 3) / np.linalg.norm(x, axis=1))[:, None]
    return x

def fem(x):
    T = Delaunay(x).simplices; P = x[T]                                  # (nt, 4, 3)
    E = P[:, 1:] - P[:, :1]; vol = np.abs(np.linalg.det(E)) / 6
    keep = vol > 1e-12 * np.median(vol); T, P, E, vol = T[keep], P[keep], E[keep], vol[keep]
    Ginv = np.linalg.inv(E)                                              # gradients of barycentric coords 1..3
    g = np.concatenate([-Ginv.sum(axis=2, keepdims=True), Ginv], axis=2) # (nt, 3, 4): grad lambda_a = g[:, :, a]
    loc = np.einsum('tia,tib->tab', g, g) * vol[:, None, None]
    n = len(x); K = np.zeros((n, n))
    for a in range(4):
        for b in range(4): np.add.at(K, (T[:, a], T[:, b]), loc[:, a, b])
    M = np.zeros(n); np.add.at(M, T.ravel(), np.repeat(vol / 4, 4)); return K, M

def grid_ball(R):
    r = int(np.ceil(R)); g = np.array(list(itertools.product(range(-r, r + 1), repeat=3)), float) + 0.5 * 0  # integer grid
    x = g[np.linalg.norm(g, axis=1) <= R]; idx = {tuple(p.astype(int)): i for i, p in enumerate(x)}
    n = len(x); K = np.zeros((n, n))
    for i, p in enumerate(x.astype(int)):
        for d in np.eye(3, dtype=int):
            j = idx.get(tuple(p + d))
            if j is not None: K[i, i] += 1; K[j, j] += 1; K[i, j] -= 1; K[j, i] -= 1
    return x, K, np.ones(n)

def entropies(x, K, M, m, normals=NORMALS, offset=None):
    s = 1 / np.sqrt(M); W = s[:, None] * (K + m * m * np.diag(M)) * s[None, :]
    w, V = np.linalg.eigh(W); w = np.clip(w, 1e-300, None)
    X = (V / np.sqrt(w)) @ V.T / 2; P = (V * np.sqrt(w)) @ V.T / 2
    out = {}
    c = np.zeros(3) if offset is None else offset
    for k, nv in normals.items():
        A = (x - c) @ nv < 0
        ev = np.linalg.eigvals(X[np.ix_(A, A)] @ P[np.ix_(A, A)]).real
        nu = np.sqrt(np.clip(ev, 0.25, None)); a, b = nu + 0.5, nu - 0.5
        out[k] = float(np.sum(a * np.log(a) - np.where(b > 0, b * np.log(np.where(b > 0, b, 1)), 0)))
    return out

if __name__ == '__main__' and sys.argv[1:] == ['time']:
    for R in (6, 8):
        t = time.process_time(); x = random_ball(R, 1); K, M = fem(x); t1 = time.process_time() - t
        entropies(x, K, M, 0.5); print('R', R, 'n', len(x), 'fem s', round(t1, 2), 'total s', round(time.process_time() - t, 2), flush=True)

PLAN = dict(m=0.5, random={8: 16, 10: 12, 12: 8}, grid=(8, 10, 12), stop_core_h=1.0)
if __name__ == '__main__' and sys.argv[1:] == ['run']:
    o = Path('results/EX-GC181'); o.mkdir(parents=True, exist_ok=True); f = o / 'EX-GC181_results.json'
    res = json.loads(f.read_text()) if f.exists() else dict(plan={k: (v if not isinstance(v, dict) else {str(a): b for a, b in v.items()}) for k, v in PLAN.items()}, grid={}, random={}, cpu_s=0.0)
    t0 = time.process_time(); base = res['cpu_s']
    def save(): res['cpu_s'] = base + time.process_time() - t0; f.write_text(json.dumps(res, indent=1) + '\n')
    for R in PLAN['grid']:
        if str(R) in res['grid']: continue
        x, K, M = grid_ball(R); res['grid'][str(R)] = dict(n=len(x), S=entropies(x, K, M, PLAN['m'])); save(); print('grid', R, flush=True)
    for R, ns in PLAN['random'].items():
        for s in range(ns):
            key = f'R{R}_s{s}'
            if key in res['random']: continue
            if (base + time.process_time() - t0) / 3600 > PLAN['stop_core_h']: print('in-run stop'); save(); sys.exit()
            x = random_ball(R, 20261224 + 1000 * R + s); K, M = fem(x)
            res['random'][key] = dict(R=R, seed=20261224 + 1000 * R + s, n=len(x), S=entropies(x, K, M, PLAN['m'])); save(); print(key, flush=True)
    save(); print('done', res['cpu_s'])
