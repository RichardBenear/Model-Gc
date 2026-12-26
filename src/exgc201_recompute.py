"""EX-GC201 separate check: standard library statistics (leave-one-out errors), curvature integrals from sympy instead of the stored ones, Newton coefficient of
the 2+1 records by a closed-form one-parameter fit, and the 4D small-amplitude Einstein integral.  Shared: the raw records.  python src/exgc201_recompute.py"""
import json, math
from pathlib import Path
import sympy as sy
from scipy.integrate import quad
R = Path(__file__).resolve().parents[1]; out = {}
def curv(g, X):
    n = len(X); gi = g.inv(); r = range(n)
    G = [[[sum(gi[l, s] * (sy.diff(g[s, a], X[b]) + sy.diff(g[s, b], X[a]) - sy.diff(g[a, b], X[s])) for s in r) / 2 for b in r] for a in r] for l in r]
    Ric = lambda a, b: sum(sy.diff(G[l][a][b], X[l]) - sy.diff(G[l][a][l], X[b]) + sum(G[l][l][s] * G[s][a][b] - G[l][b][s] * G[s][a][l] for s in r) for l in r)
    return sy.sqrt(g.det()) * sum(gi[a, b] * Ric(a, b) for a in r for b in r)
def metric(kind, e, k, z, n):
    if kind == 'tt1': g = sy.eye(n); a = sy.sqrt(1 + (e * sy.cos(k * z)) ** 2); g[0, 0] = g[1, 1] = a; g[0, 1] = g[1, 0] = e * sy.cos(k * z); return g
    I0 = sum((1.5 * .5) ** (2 * j) / math.factorial(j) ** 2 for j in range(20)); return sy.exp(2 * (e * sy.cos(k * z) - sy.log(I0) / 3)) * sy.eye(3)      # <exp(3 e cos)> = I0(3e), e = 1/2
X3 = sy.symbols('x0:3', real=True); X4 = sy.symbols('x0:4', real=True); IR = {}
for L in (12, 16):
    for c in ('tt1', 'conf1'):
        f = sy.lambdify(X3[2], curv(metric(c, sy.Rational(1, 2), 2 * sy.pi / L, X3[2], 3), X3), 'math'); IR[L, c] = L ** 2 * quad(f, 0, L, limit=300)[0]
def rec(L, m):
    S = {'tt1': [], 'conf1': []}
    for p in sorted((R / 'results/EX-GC140/records').glob(f'lat_L{L}_n1_*.json')):
        o = json.loads(p.read_text()).get('out') or {}
        if not o or sum(v['inc'] for v in o.values()): continue
        for c in S: S[c].append(sum(o[f'{c}_{s}0.5']['F'][m] for s in ('', '-')) / 2 - o['0']['F'][m])
    return S
def loo(x):
    n = len(x); t = sum(x); q = [(t - v) / (n - 1) for v in x]; a = t / n; return a, math.sqrt((n - 1) / n * sum((v - a) ** 2 for v in q))
for m in ('0.3', '0.6', '0.9', '1.2'):
    k = {(L, c): [d / IR[L, c] for d in v] for L in (12, 16) for c, v in rec(L, m).items()}; num = den = 0
    for L in (12, 16):                                   # best common value of the two channels of a box, covariance kept (2x2 closed form)
        (a, sa), (b, sb) = loo(k[L, 'tt1']), loo(k[L, 'conf1']); n = len(k[L, 'tt1']); cab = sum((x - a) * (y - b) for x, y in zip(k[L, 'tt1'], k[L, 'conf1'])) / (n * (n - 1))
        w = (sa ** 2 + sb ** 2 - 2 * cab) / (sa ** 2 * sb ** 2 - cab ** 2); v = (a * (sb ** 2 - cab) + b * (sa ** 2 - cab)) / (sa ** 2 + sb ** 2 - 2 * cab); num += w * v; den += w
    out[m] = dict(newton=num / den, se=den ** -.5, channels={f'L{L} {c}': loo(v) for (L, c), v in k.items()})
f = json.loads((R / 'results/EX-GC201/EX-GC201_fit.json').read_text()); out['max_rel_diff_newton_vs_fit'] = max(abs(out[m]['newton'] / f[m]['newton']['b'][0] - 1) for m in f)
e, kk = sy.symbols('e k', positive=True); dens = sy.simplify(sy.diff(curv(metric('tt1', e, kk, X4[3], 4), X4), e, 2).subs(e, 0)); av = sy.simplify(sy.integrate(dens, (X4[3], 0, 2 * sy.pi / kk)) * kk / (2 * sy.pi)); out['4D d2(sqrt g R)/de2 average'] = str(av)
for tag, L, d, pat in (('Poisson L8', 8, 149, 'D_L8_P_*'), ('Poisson L12', 12, 148, '*')):
    x = []
    for p in sorted((R / f'results/EX-GC{d}/records').glob(pat)):
        c = json.loads(p.read_text())['out']['ch']; F = [c[q]['flav'][0] for q in ('cos1', 'sin1', 'cos2', 'sin2')]; I = [float(av.subs(kk, 2 * math.pi * n / L)) * L ** 4 for n in (1, 2)]; x.append((F[2] + F[3] - F[0] - F[1]) / 2 / (I[1] - I[0]))
    out[tag] = loo(x)
q = json.loads((R / 'results/EX-GC201/EX-GC201_4d.json').read_text()); out['4D rel diff'] = [out[t][0] / q[t]['kappa_diff']['mean'][0] - 1 for t in ('Poisson L8', 'Poisson L12')]
(R / 'results/EX-GC201/EX-GC201_recompute.json').write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1))
