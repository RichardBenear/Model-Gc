"""EX-GC171 Stage A2: re-run with the consistent frame reading (ii'), gammas S_j^-1 g S_j (spec/EX-GC171_plan.md,
Stage A2 frozen section). Closed-form winding-2 margin (Gauss-Legendre, p = pi u^2) and matrix midpoint grids.
-> results/EX-GC171/exgc171_A2.json. Our construction."""
import json, sys, time, platform
from pathlib import Path
import numpy as np
from scipy.linalg import expm
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc171 as X

orig = X.site_gammas
def site_gammas(w, n, reading):
    if reading != 'iic':
        return orig(w, n, reading)
    out = []
    for j in range(n):
        S = expm(-(w * np.pi * j / (2 * n)) * X.G12); Si = np.linalg.inv(S)
        out.append([Si @ g @ S for g in X.G])
    return out
X.site_gammas = site_gammas


def gl_grid(order):
    x, wt = np.polynomial.legendre.leggauss(order); u = (x + 1) / 2
    p, w = np.pi * u * u, wt * u                         # p in [0, pi], weight ~ dp (normalised below)
    P = np.stack(np.meshgrid(p, p, p, p, indexing='ij'), -1).reshape(-1, 4)
    Wt = (w[:, None, None, None] * w[None, :, None, None] * w[None, None, :, None] * w[None, None, None, :]).ravel()
    return P, Wt / Wt.sum()


def dV_closed(n, r, order, t=X.T):
    P, Wt = gl_grid(order)
    s2 = np.sum(np.sin(P) ** 2, 1); W = r * np.sum(1 - np.cos(P), 1)
    A = s2 + (W + t) ** 2 + t * t; B = 2 * t * (W + t)
    rho = (A - np.sqrt(A * A - B * B)) / np.abs(B)
    q = (np.sign(B) * rho) ** n
    f = lambda th: -(2 / n) * float(Wt @ np.log(1 - 2 * q * np.cos(th) + q * q))
    return f(np.pi) - f(0.0)


t0 = time.process_time()
out = dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__, t=X.T)
dirs = {'in_plane': [1, 0, 0, 0], 'out_plane': [0, 0, 1, 0], 'diag12': [2 ** -.5, 2 ** -.5, 0, 0], 'time': [0, 0, 0, 1]}
R1 = []
for n in (4, 8, 12, 16, 24):
    s0 = X.smin(X.Dmat(np.zeros(4), 2, n, 'iic', 1)[0]); dev = 0.0; c2 = {}
    for name, d in dirs.items():
        sig = {}
        for s in (0.01, 0.02, 0.04, 0.08):
            p = s * np.array(d); sig[s] = X.smin(X.Dmat(p, 2, n, 'iic', 1)[0]); dev = max(dev, abs(sig[s] - X.sigma_closed(p, n, 1)))
        a, b = (sig[0.01] ** 2 - s0 ** 2) / 1e-4, (sig[0.02] ** 2 - s0 ** 2) / 4e-4
        c2[name] = (4 * a - b) / 3
    R1.append(dict(n=n, closed_dev=dev, c2=c2, aniso=abs(c2['in_plane'] - c2['out_plane']) / c2['out_plane']))
out['R1'] = R1
R2 = []
for n in (4, 8, 12, 16, 24):
    for r in (1, -1):
        d32, d48 = dV_closed(n, r, 32), dV_closed(n, r, 48)
        R2.append(dict(n=n, r=r, dV32=d32, dV48=d48, rel=abs(d32 / d48 - 1)))
        print('R2', n, r, d32, d48, flush=True)
out['R2'] = R2
R34 = []
for n in (4, 8, 12):
    row = dict(n=n, L={})
    for L in (12, 16, 20):
        v = {w: X.V(w, n, 'iic', 1, L) for w in ((0, 1, 2, 3) if L == 12 else (0, 1, 2))}
        row['L'][L] = dict(d1=v[1] - v[0], d2=v[2] - v[0], d3=(v[3] - v[0]) if 3 in v else None)
        print('R34', n, L, row['L'][L], round(time.process_time() - t0), flush=True)
    row['closed48_r1'] = next(x['dV48'] for x in R2 if x['n'] == n and x['r'] == 1)
    R34.append(row)
out['R3R4'] = R34
out['cpu_s'] = time.process_time() - t0
(X.D / 'exgc171_A2.json').write_text(json.dumps(out, indent=1, default=float))
print('cpu', out['cpu_s'])
