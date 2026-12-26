"""EX-GC205 scorer.  python src/exgc205_score.py"""
import json, math
from pathlib import Path
import numpy as np
OUT = Path(__file__).resolve().parents[1] / 'results/EX-GC205'; IR = 12 * math.sqrt(8 * math.pi ** 2 / 3); MASS = (.2, .6, 1.2); SHEAR = {.2: .00627, .6: .00582, 1.2: .00481}; KVS = .03829


def longwave(u):
    """-(1/2) sum over scalar modes of the unit 4-sphere, ln(l(l+3) + u), local (power and polynomial) divergences removed; large u: -u^2 ln u/24 + u ln u/6 - 29 ln u/180 + u^2/16 - u/6"""
    M = 400; g = lambda v: v * (v * v - .25) / 3; w = u - 2.25; h = lambda v: g(v) * np.log(v * v + w); v = np.arange(2.5, M); P = lambda x: (lambda y: y * y / 2 * math.log(y) - y * y / 4 - (w + .25) * (y * math.log(y) - y))(x + w)
    h1 = (M * M - 1 / 12) * math.log(M * M + w) + g(M) * 2 * M / (M * M + w); L = math.log(M * M + w); D = M * M + w; h3 = 2 * L + 6 * M * 2 * M / D + 3 * (M * M - 1 / 12) * (2 / D - 4 * M * M / D ** 2) + g(M) * (-12 * M / D ** 2 + 16 * M ** 3 / D ** 3)
    return -.5 * (g(1.5) * math.log(u) + h(v).sum() - (P(M * M) - P(4.)) / 6 + h1 / 24 - 7 * h3 / 5760 - P(4.) / 6)


def smooth(n, m): r2 = math.sqrt(3 * n / (8 * math.pi ** 2)); u = m * m * r2; return longwave(u) - (-u * u / 24 + u / 6 - 29 / 180) * math.log(r2)


def fit(n, y, e, p): A = np.stack([n ** (1 - j / 2) for j in range(p)], 1) / e[:, None]; C = np.linalg.inv(A.T @ A); x = C @ A.T @ (y / e); return x, C, float(((y / e - A @ x) ** 2).sum())


def main():
    Z = np.load(OUT / 'sphere.npz'); ns = np.array(sorted(int(k[1:]) for k in Z.files), float); D = [Z[f'n{int(n)}'] for n in ns]; F = json.loads((OUT / 'flat.json').read_text())['runs']; o = dict(networks={int(n): len(x) for n, x in zip(ns, D)}, boxes=len(F))
    d = np.array([f['drops'] for f in F]); m2 = np.array([f['m2'] for f in F]); o['m2'] = [float(m2.mean()), float(m2.std(ddof=1) / len(m2) ** .5)]
    def sph(col, al, m=None):
        y = [x[:, 1 + col] + al * x[:, 4] if col < 3 else x[:, 4] for x in D]; Y = np.array([v.mean() for v in y]); e = np.array([v.std(ddof=1) / len(v) ** .5 for v in y]); add = 0.
        if m: Y = Y - np.array([smooth(n, m) for n in ns]); add = m * m * (math.log(m * m) - 1) / (192 * math.pi ** 2)
        x, C, chi = fit(ns, Y, e, 4); k = ns >= 384; x3, C3, _ = fit(ns[k], Y[k], e[k], 3); return dict(kappa=float(x[1] / IR + add), err=float(C[1, 1] ** .5 / IR), syst=float(abs(x3[1] - x[1]) / IR), chi2=chi, dof=len(ns) - 4, per_point=float(x[0]))
    o['sum_ln_V'] = sph(3, 0); shift = o['m2'][0] / 24; o['sum_ln_V_true'] = dict(kappa=o['sum_ln_V']['kappa'] - shift, shift=shift); o['mass'] = {}
    for c, m in enumerate(MASS):
        a = d[..., 1 + c]; b = d[..., 4]; f = lambda k: -np.cov(a[k].ravel(), b[k].ravel())[0, 1] / b[k].var(ddof=1); al = f(slice(None)); J = [f(np.arange(len(a)) != i) for i in range(len(a))]; ea = math.sqrt((len(J) - 1) * np.var(J)); q = np.quantile(d[..., 0], np.linspace(0, 1, 6)); bins = np.clip(np.searchsorted(q, d[..., 0]) - 1, 0, 4)
        R = dict(alpha_idle=float(al), alpha_err=float(ea), scatter={str(round(s, 3)): float((a + s * b).std(ddof=1)) for s in (0, al, .5)}, by_cell_size=dict(edges=q.tolist(), **{str(round(s, 3)): [float((a + s * b)[bins == i].mean()) for i in range(5)] for s in (0, al, .5)}))
        R['kappa'] = {k: sph(c, s, m) for k, s in (('alpha0', 0), ('idle', al), ('half', .5))}; h = R['kappa']['half']; R['kappa']['half_true_volume'] = h['kappa'] - .5 * shift; R['kappa']['idle_true_volume'] = R['kappa']['idle']['kappa'] - al * shift
        R['kappa_zero_alpha'] = -R['kappa']['alpha0']['kappa'] / o['sum_ln_V']['kappa']; R['sphere_over_shear'] = [h['kappa'] / SHEAR[m], math.hypot(h['err'], h['syst']) / SHEAR[m]]; o['mass'][str(m)] = R
    p = o['mass']['0.6']; k = p['kappa']; o['scores'] = dict(I1=bool(.15 <= p['alpha_idle'] <= .30), I2=bool(k['idle']['kappa'] < -3 * math.hypot(k['idle']['err'], k['idle']['syst'])), I3=bool(.0044 <= k['half']['kappa'] <= .0073), I4=bool(abs(o['sum_ln_V']['kappa'] - .038) <= .003), I5=bool(k['half_true_volume'] < 0))
    (OUT / 'score.json').write_text(json.dumps(o, indent=1) + '\n'); print(json.dumps(o, indent=1))


if __name__ == '__main__':
    for u in (30., 300.): L = math.log(u); print('long-wave check', u, longwave(u) - (-u * u * L / 24 + u * L / 6 - 29 / 180 * L + u * u / 16 - u / 6))
    main()
