"""EX-GC164: internal-ring twist screen (Heim / Hosotani). Main path: explicit ring-mode sum.

Flat P20 Whitney 4D operator; per 4D cell and per ring site, V(theta) = -(8/n) sum_fields c sum_j <L(S+|mu_j|^2)>,
with L the exact average over the 4th momentum and S the 3D sum (Gauss-Legendre, P20's p = pi u^2 map,
permutation-symmetric 3D nodes).  Plan: spec/EX-GC164_plan.md.  Our construction.
Run: python src/exgc164.py   (writes results/EX-GC164/exgc164_main.json)
"""
import os
for k in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[k] = '1'
import json, time, platform
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'results/EX-GC164'
SETS = {'A': (0.4, 0.5, 0.6), 'A/2': (0.2, 0.25, 0.3)}
TS = (0.5, 1.0)
NS = (2, 3, 4, 6, 8, 12, 16, 24, 32)
NTH = 17                                   # theta grid on [0, pi], step pi/16 (pi/2 included)
THETA = np.linspace(0, np.pi, NTH)


def d(p):
    return 6 * (1 - np.cos(p)) / (2 + np.cos(p))


def L(z):
    """Exact average over p4 of ln(z + d(p4)) (Whitney), constant ln(2+sqrt3) removed."""
    return np.log(2 * z + 6 + np.sqrt(3 * z * (z + 12))) - np.log(2 + np.sqrt(3))


def nodes3(order):
    """Symmetric 3D quadrature: returns S = sum of three d(p), weights (normalized to 1)."""
    x, w = np.polynomial.legendre.leggauss(order)
    u = (x + 1) / 2
    a, wu = d(np.pi * u * u), w * u
    S, W = [], []
    for i in range(order):
        for j in range(i, order):
            k = np.arange(j, order)
            mult = np.where((i == j) & (j == k), 1, np.where((i == j) | (j == k), 3, 6))
            S.append(a[i] + a[j] + a[k]); W.append(mult * wu[i] * wu[j] * wu[k])
    S, W = np.concatenate(S), np.concatenate(W)
    return S, W / W.sum()


def weights(Ms):
    x = np.array([0.0] + [m * m for m in Ms])
    c = np.array([1 / np.prod([xi - xj for j, xj in enumerate(x) if j != i]) for i, xi in enumerate(x)])
    return c / c[0]


def mu2(kind, M, t, k):
    if kind == 'W':
        return np.abs(M + t * (1 - np.exp(1j * k))) ** 2
    if kind == 'naive':
        return M * M + (t * np.sin(k)) ** 2
    if kind == 'hop':
        return np.full_like(k, t * t) + M * M
    raise ValueError(kind)


def V_field(S, W, kind, M, t, n, theta):
    """-(8/n) sum_j <L(S + |mu_j|^2)> for one field, weight 1."""
    k = (2 * np.pi * np.arange(n) + theta) / n
    m2 = mu2(kind, M, t, k)
    return -(8 / n) * sum(float(W @ L(S + x)) for x in m2)


def fields(setname, mode):
    """mode: 'light', 'paired', 'plus', 'minus'. Returns list of (weight, M)."""
    F = [(1.0, 0.0)]
    if mode == 'light':
        return F
    Ms, c = SETS[setname], weights(SETS[setname])[1:]
    for ci, M in zip(c, Ms):
        if mode == 'paired':
            F += [(ci / 2, M), (ci / 2, -M)]
        else:
            F += [(ci, M if mode == 'plus' else -M)]
    return F


def scan(S, W, kind, F, t, n, thetas=THETA):
    return np.array([sum(c * V_field(S, W, kind, M, t, n, th) for c, M in F) for th in thetas])


def main():
    t0 = time.process_time()
    S, W = nodes3(64)
    out = dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__,
               order=64, theta=THETA.tolist(), weights={k: weights(v).tolist() for k, v in SETS.items()}, runs=[])
    for t in TS:
        for n in NS:
            light = scan(S, W, 'W', fields(None, 'light'), t, n)
            out['runs'].append(dict(kind='W', mode='light', set=None, t=t, n=n, V=light.tolist()))
            for kind in ('naive', 'hop'):
                v = scan(S, W, kind, fields(None, 'light'), t, n)
                out['runs'].append(dict(kind=kind, mode='light', set=None, t=t, n=n, V=v.tolist()))
            for sn in SETS:
                for mode in ('paired', 'plus', 'minus'):
                    v = scan(S, W, 'W', fields(sn, mode), t, n)
                    out['runs'].append(dict(kind='W', mode=mode, set=sn, t=t, n=n, V=v.tolist()))
        print('t', t, 'done', round(time.process_time() - t0, 1), 's', flush=True)
    # G2: quadrature convergence, light W, n=32, t=1, Delta(pi)
    g2 = {}
    for order in (40, 48, 64):
        S2, W2 = nodes3(order)
        v = scan(S2, W2, 'W', fields(None, 'light'), 1.0, 32, np.array([0, np.pi]))
        g2[order] = float(v[1] - v[0])
    out['G2'] = g2
    out['cpu_s'] = time.process_time() - t0
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / 'exgc164_main.json').write_text(json.dumps(out, indent=1))
    print('cpu', out['cpu_s'], 'G2', g2)


if __name__ == '__main__':
    main()
