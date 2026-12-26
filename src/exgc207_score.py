"""EX-GC207 scorer.  Mean ln Z on n-point spheres = a n + b sqrt(n) + c + d / sqrt(n) after removing the known long-wave part; kappa = b / 61.56 + known mass term.
site: noise reduced by EX-GC206's four control quantities on the same points.  link: noise reduced by the number of links, whose mean is known exactly.  python src/exgc207_score.py"""
import json, math
from pathlib import Path
import mpmath as mp, numpy as np
from exgc205_score import IR, longwave as scalar_long, smooth as scalar_smooth
from exgc206_score import fit
OUT = Path(__file__).resolve().parents[1] / 'results/EX-GC207'; MASS = (.6, .2); ES = (.303, 1.); NS = (96, 192, 384, 768, 1536); FERMION, SCALAR = (-.0347, .0031), (.0058, .0009)


def transverse(u):
    """-(1/2) sum over transverse vector modes of the unit 4-sphere, (nu)(nu^2 - 9/4) ln(nu^2 - 1/4 + u) for nu = 5/2, 7/2, ..., local divergences removed; large u: -u^2 ln u/8 - u ln u/2 - 19 ln u/60 + 3 u^2/16 + u/2"""
    M = 400.; w = u - .25; b = 2.25; g = lambda v: v ** 3 - b * v; v = np.arange(2.5, M); P = lambda x: (lambda y: y * y / 2 * math.log(y) - y * y / 4 - (b + w) * (y * math.log(y) - y))(x + w); D = M * M + w; L = math.log(D); g1, g2 = 3 * M * M - b, 6 * M; l1, l2, l3 = 2 * M / D, 2 / D - 4 * M * M / D ** 2, -12 * M / D ** 2 + 16 * M ** 3 / D ** 3
    return -.5 * float((g(v) * np.log(v * v + w)).sum() - P(M * M) / 2 + (g1 * L + g(M) * l1) / 24 - 7 * (6 * L + 3 * g2 * l1 + 3 * g1 * l2 + g(M) * l3) / 5760)


def photon_smooth(n, m): r2 = math.sqrt(3 * n / (8 * math.pi ** 2)); u = m * m * r2; return transverse(u) - scalar_long(u) + .5 * math.log(u) - (-u * u / 12 - 2 * u / 3 + 31 / 90) * math.log(r2)


def mean_links(n):
    """exact mean number of links between n uniform points on the 4-sphere (EX-GC204)"""
    mp.mp.dps = 25; q = lambda h: (2 + 3 * h - h ** 3) / 4; c = 1 / mp.quad(lambda h: (1 - h * h) ** 7, [-1, 1]); s = 1 / mp.sqrt(n); P = [mp.mpf(1)] + [1 - x * s for x in (.5, 1, 2, 3, 4, 6, 8, 11) if x * s < 2] + [mp.mpf(-1)]; return float(3 * n - 6 + mp.binomial(n, 5) * c * mp.quad(lambda h: (1 - h * h) ** 7 * q(h) ** (n - 5), P[::-1]))


def reduce(y, X, means, ns):
    """regression on control quantities X (one array per size), common coefficients + a 1/sqrt(n) part"""
    k = X[0].shape[1]; A = np.concatenate([np.hstack([(x - x.mean(0)), (x - x.mean(0)) / n ** .5]) / n ** .5 for x, n in zip(X, ns)]); b = np.linalg.lstsq(A, np.concatenate([(v - v.mean()) / n ** .5 for v, n in zip(y, ns)]), rcond=None)[0]; B = [b[:k] + b[k:] / n ** .5 for n in ns]
    Y = np.array([(v - x @ w).mean() + m @ w for v, x, w, (m, _) in zip(y, X, B, means)]); e = np.array([math.hypot((v - x @ w).std(ddof=1) / len(v) ** .5, 0 if c is None else (c @ w).std(ddof=1) / len(c) ** .5) for v, x, w, (_, c) in zip(y, X, B, means)]); return Y, e


def kappa(ns, Y, e, add=0.):
    """five sizes: four terms, checked by three terms without n = 96; four sizes: three terms, checked by four; three sizes: two terms, checked without n = 96"""
    N = len(ns); x, C, chi = fit(ns, Y, e, {5: 4, 4: 3, 3: 2}[N]); a = fit(ns, Y, e, 4)[0] if N == 4 else fit(ns[1:], Y[1:], e[1:], N - 2 if N == 5 else 2)[0]; return dict(kappa=float(x[1] / IR + add), stat=float(C[1, 1] ** .5 / IR), syst=float(abs(a[1] - x[1]) / IR), chi2=chi, means=Y.tolist(), errors=e.tolist())


def main():
    o = dict(site={}, link={}); Z = np.load(OUT / 'site.npz'); G = np.load(OUT.parent / 'EX-GC206/sphere.npz'); c1 = np.load(OUT.parent / 'EX-GC205/sphere.npz'); c2 = np.load(OUT.parent / 'EX-GC206/controls.npz'); ns = np.array(NS, float); D, X, M = [], [], []
    for n in NS: rec = {int(z[0]): z[3:7] for z in G[f'n{n}']}; z = np.array([q for q in Z[f'n{n}'] if int(q[0]) in rec]); D.append(z[:, 1:]); X.append(np.array([rec[int(q)] for q in z[:, 0]])); c = np.concatenate([c1[f'n{n}'][:, 1:5], c2[f'n{n}'][:, 1:5]]); M.append((c.mean(0), c))
    o['site_networks'] = {n: len(d) for n, d in zip(NS, D)}
    for a, m in enumerate(MASS):
        u = 3 * a; mt = m * m * (math.log(m * m) - 1) / (192 * math.pi ** 2)
        for k, f, sub, add in (('photon', lambda d: d[:, u + 1] - 2 * d[:, u + 2], lambda n: photon_smooth(n, m), -4 * mt), ('scalar', lambda d: d[:, u + 2], lambda n: scalar_smooth(n, m), mt), ('vector without Ricci - 4 scalars', lambda d: d[:, u] - 4 * d[:, u + 2], lambda n: 0., 0.), ('Ricci term', lambda d: d[:, u + 1] - d[:, u], lambda n: 0., 0.)):
            Y, e = reduce([f(d) for d in D], X, M, ns); o['site'][f'{k} m{m}'] = kappa(ns, Y - np.array([sub(n) for n in NS]), e, add)
    Z = np.load(OUT / 'link.npz'); nl = sorted(int(k[1:]) for k in Z.files if len(Z[k]) > 2); D = {n: Z[f'n{n}'][:, 1:] for n in nl}; o['link_networks'] = {n: len(D[n]) for n in nl}; EL = {n: mean_links(n) for n in nl}; o['links_mean_minus_exact_over_error'] = {n: float((D[n][:, 0].mean() - EL[n]) / D[n][:, 0].std(ddof=1) * len(D[n]) ** .5) for n in nl}
    lg = lambda n: -31 / 90 * .5 * math.log(3 * n / (8 * math.pi ** 2)); free = lambda d, n: d[:, 0] - n + 1
    Q = {'-(1/2) ln det K': (lambda d, n: d[:, 6], nl), '(1/2) sum ln w2': (lambda d, n: d[:, 4], nl), '(1/2) sum ln w1': (lambda d, n: d[:, 3], nl), 'sum ln V': (lambda d, n: 2 * d[:, 5], nl)}; nf = [n for n in nl if n <= 384]
    for i, e in enumerate(ES): Q[f'angle small-charge e{e}'] = (lambda d, n, e=e: d[:, 6] + free(d, n) * math.log(e / math.sqrt(2 * math.pi)), nl); Q[f'flux small-charge e{e}'] = (lambda d, n, e=e: d[:, 6] + free(d, n) * math.log(e / math.sqrt(2 * math.pi)) + d[:, 4] + d[:, 1] * math.log(math.sqrt(2 * math.pi) / e), nl); Q[f'angle finite - small-charge e{e}'] = (lambda d, n, i=i, f=Q[f'angle small-charge e{e}'][0]: d[:, 7 + 2 * i] - f(d, n), nf); Q[f'flux finite - small-charge e{e}'] = (lambda d, n, i=i, f=Q[f'flux small-charge e{e}'][0]: d[:, 8 + 2 * i] - f(d, n), nf)
    for k, (f, sz) in Q.items(): s = np.array(sz, float); y = [f(D[n], n) for n in sz]; ok = [np.isfinite(v) for v in y]; Y, e = reduce([v[q] for v, q in zip(y, ok)], [D[n][q, :1] for n, q in zip(sz, ok)], [(np.array([EL[n]]), None) for n in sz], s); o['link'][k] = kappa(s, Y - np.array([lg(n) if k[0] in '-af' and 'finite' not in k else 0. for n in sz]), e)
    for e in ES:
        for l in ('angle', 'flux'): x, y = o['link'][f'{l} small-charge e{e}'], o['link'][f'{l} finite - small-charge e{e}']; o['link'][f'{l} e{e}'] = dict(kappa=x['kappa'] + y['kappa'], stat=math.hypot(x['stat'], y['stat']), syst=math.hypot(x['syst'], y['syst']), chi2=x['chi2'] + y['chi2'])
    g = lambda k, q: (o[k][q]['kappa'], math.hypot(o[k][q]['stat'], o[k][q]['syst'])); p = g('site', 'photon m0.6'); a, b = g('link', 'angle e0.303'), g('link', 'flux e0.303'); r = g('site', 'Ricci term m0.6'); v = g('site', 'vector without Ricci - 4 scalars m0.6'); c = g('link', 'angle small-charge e0.303'); f = g('link', 'flux small-charge e0.303')
    o['mix'] = dict(nature_site=4 * SCALAR[0] + 22.5 * FERMION[0] + 12 * p[0], needed_per_photon=-(4 * SCALAR[0] + 22.5 * FERMION[0]) / 12)
    o['scores'] = dict(Q1=bool(p[0] < -3 * p[1] and -.10 <= p[0] <= -.03), Q2=bool(abs(v[0]) < .010), Q3=bool(-.10 <= r[0] <= -.05), Q4=bool(a[0] > 3 * a[1] and b[0] < -3 * b[1]), Q5=bool(2 <= a[0] <= 5 and -8 <= b[0] <= -2), Q6=bool(abs(a[0] / c[0] - 1) < .2 and abs(b[0] / f[0] - 1) < .2)); (OUT / 'score.json').write_text(json.dumps(o, indent=1) + '\n')
    for t in ('site', 'link'): [print('%-42s %9.4f +- %.4f (stat) %.4f (syst) chi2 %.1f' % (k, x['kappa'], x['stat'], x['syst'], x['chi2'])) for k, x in o[t].items()]
    print({k: x for k, x in o.items() if k not in ('site', 'link')})


if __name__ == '__main__':
    for u in (30., 300.): L = math.log(u); print('long-wave check', u, transverse(u) - (-u * u * L / 8 - u * L / 2 - 19 / 60 * L + 3 * u * u / 16 + u / 2), scalar_long(u) - (-u * u * L / 24 + u * L / 6 - 29 / 180 * L + u * u / 16 - u / 6))
    print('exact links', mean_links(6), mean_links(200)); main()
