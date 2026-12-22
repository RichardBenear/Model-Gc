"""EX-GC164 separate recompute path (G1, G3, F5). Shares only numpy and the plan's definitions with src/exgc164.py.

G1: closed-form ring product ln|1-(s r)^n e^{i theta}|^2 on an explicit 4D Gauss-Legendre grid, compared with the
    main path (analytic 4th direction) and, strictly, with an explicit mode sum on the same 4D grid.
G3: uniform midpoint grid over all four momenta (40^4), closed-form ring, n <= 8, t = 1.
F5: clock derivative / kinetic mass of the lightest ring mode (n 32, t 1, theta pi) for ring-hop weights N and N^2.
"""
import os
for k in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[k] = '1'
import json, time
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
MAIN = json.loads((ROOT / 'results/EX-GC164/exgc164_main.json').read_text())
SETS = {'A': (0.4, 0.5, 0.6), 'A/2': (0.2, 0.25, 0.3)}


def dW(p):
    return 6 * (1 - np.cos(p)) / (2 + np.cos(p))


def wts(Ms):  # divided-difference weights, light field at 0 has weight 1
    x = [0.0] + [m * m for m in Ms]
    c = [1 / np.prod([a - b for b in x if b != a]) for a in x]
    return [ci / c[0] for ci in c]


def fieldlist(s):
    if s is None:
        return [(1.0, 0.0)]
    c = wts(SETS[s])
    return [(1.0, 0.0)] + [(ci / 2, sg * M) for ci, M in zip(c[1:], SETS[s]) for sg in (1, -1)]


def closed_delta(S4, w, F, t, n, theta):
    tot = 0.0
    for c, M in F:
        a, b = M + t, t
        if a == 0:            # ring term reduces to t e^{ik}: |mu| constant, no theta dependence
            continue
        A, B = S4 + a * a + b * b, 2 * a * b
        r = (A - np.sqrt(A * A - B * B)) / abs(B)
        q = (np.sign(B) * r) ** n
        tot += c * -(8 / n) * float(w @ (np.log(1 - 2 * q * np.cos(theta) + q * q) - np.log((1 - q) ** 2)))
    return tot


def modesum_delta(S4, w, F, t, n, theta):
    tot = 0.0
    for c, M in F:
        V = lambda th: sum(float(w @ np.log(S4 + abs(M + t * (1 - np.exp(1j * (2 * np.pi * j + th) / n))) ** 2)) for j in range(n))
        tot += c * -(8 / n) * (V(theta) - V(0.0))
    return tot


def main_delta(kind, mode, s, t, n):
    for r in MAIN['runs']:
        if (r['kind'], r['mode'], r['set'], r['t'], r['n']) == (kind, mode, s, t, n):
            return r['V'][-1] - r['V'][0]


t0 = time.process_time()
# 4D GL grid (order 24 in the first three, 64 in the 4th; p = pi u^2 map)
x, w = np.polynomial.legendre.leggauss(24); u = (x + 1) / 2
x4, w4 = np.polynomial.legendre.leggauss(64); u4 = (x4 + 1) / 2
a3, b3 = dW(np.pi * u * u), w * u
a4, b4 = dW(np.pi * u4 * u4), w4 * u4
S4 = (a3[:, None, None, None] + a3[None, :, None, None] + a3[None, None, :, None] + a4[None, None, None, :]).ravel()
W4 = (b3[:, None, None, None] * b3[None, :, None, None] * b3[None, None, :, None] * b4[None, None, None, :]).ravel()
W4 /= W4.sum()
G1 = []
for s in (None, 'A', 'A/2'):
    for t in (0.5, 1.0):
        for n in (2, 3, 8, 32):
            F = fieldlist(s)
            cf = closed_delta(S4, W4, F, t, n, np.pi)
            ms = modesum_delta(S4, W4, F, t, n, np.pi) if n <= 8 else None
            mn = main_delta('W', 'light' if s is None else 'paired', s, t, n)
            G1.append(dict(set=s, t=t, n=n, closed=cf, modesum=ms, main=mn,
                           strict=None if ms is None else abs(ms / cf - 1), vs_main=abs(cf / mn - 1)))
# G3: uniform midpoint 40^4, t = 1, n <= 8
Lg = 40; p = 2 * np.pi * (np.arange(Lg) + 0.5) / Lg; dp = dW(p)
SU = (dp[:, None, None, None] + dp[None, :, None, None] + dp[None, None, :, None] + dp[None, None, None, :]).ravel()
WU = np.full(SU.size, 1 / SU.size)
G3 = []
for s in (None, 'A', 'A/2'):
    for n in (2, 3, 4, 6, 8):
        cf = closed_delta(SU, WU, fieldlist(s), 1.0, n, np.pi)
        mn = main_delta('W', 'light' if s is None else 'paired', s, 1.0, n)
        G3.append(dict(set=s, n=n, uniform=cf, main=mn, rel=abs(cf / mn - 1)))


# Post hoc (unscored): G3 grid dependence, uniform 56^4 for paired A/2, n 2 and 8
G3_post = []
Lg = 56; p = 2 * np.pi * (np.arange(Lg) + 0.5) / Lg; dp = dW(p)
SU = (dp[:, None, None, None] + dp[None, :, None, None] + dp[None, None, :, None] + dp[None, None, None, :]).ravel()
WU = np.full(SU.size, 1 / SU.size)
for n in (2, 8):
    cf = closed_delta(SU, WU, fieldlist('A/2'), 1.0, n, np.pi)
    mn = main_delta('W', 'paired', 'A/2', 1.0, n)
    G3_post.append(dict(set='A/2', n=n, L=56, uniform=cf, main=mn, rel=abs(cf / mn - 1)))
del SU, WU


# F5: P20's uniform volume-preserving clock deformation N = e^{3v}; W dispersion
def E(m, v, pk, c):
    m2 = m * m * np.exp(6 * v * (c - 1))          # ring hop weight N^c, mass enters as (N^(c-1) m)^2 inside N^2(...)
    r = (m2 + np.exp(2 * v) * dW(pk)) * np.exp(6 * v)
    return 2 * np.arcsinh(np.sqrt(r / (4 - 2 * r / 3)))


m = 2 * np.sin(np.pi / 64)
F5 = {}
for c in (1, 2):
    h, hp = 1e-5, 1e-3
    Q = (E(m, h, 0, c) - E(m, -h, 0, c)) / (6 * h)          # dE/dlnN = (1/3) dE/dv
    kin = hp * hp / (2 * (E(m, 0, hp, c) - E(m, 0, 0, c)))
    F5[c] = dict(mass=m, rest=E(m, 0, 0, c), clock=Q, kinetic=kin, ratio=Q / kin)
out = dict(G1=G1, G3=G3, G3_post=G3_post, F5=F5, cpu_s=time.process_time() - t0,
           G1_strict_pass=all(g['strict'] <= 1e-9 for g in G1 if g['strict'] is not None),
           G1_vs_main_max=max(g['vs_main'] for g in G1),
           G3_pass=all(g['rel'] <= 0.02 for g in G3), G3_max=max(g['rel'] for g in G3),
           F5_pass=abs(F5[1]['ratio'] - 1) <= 0.01 and abs(F5[2]['ratio'] - 2) <= 0.04)
(ROOT / 'results/EX-GC164/exgc164_recompute.json').write_text(json.dumps(out, indent=1, default=float))
print({k: out[k] for k in ('G1_strict_pass', 'G1_vs_main_max', 'G3_pass', 'G3_max', 'F5_pass', 'cpu_s')})
print('F5', F5)
for g in G1: print(g)
for g in G3 + G3_post: print(g)
