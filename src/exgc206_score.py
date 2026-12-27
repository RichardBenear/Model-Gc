"""EX-GC206 scorer: mean ln weight on n-point spheres -> kappa.  Noise is reduced by four control quantities (scalar at three masses and sum ln V, flat-built cells) whose means come from
separate, cheaper spheres (EX-GC205 records and controls.npz).  python src/exgc206_score.py"""
import json, math
from pathlib import Path
import numpy as np
from exgc205_score import IR, smooth as smooth_scalar
OUT = Path(__file__).resolve().parents[1] / 'results/EX-GC206'; M = .6; NS = (96, 192, 384, 768, 1536); SHEAR = {'r1': -.01892, 'r0.5': -.01270, 'scalar': .00582}


def longwave(u):
    """+ sum over levels k = 2, 3, ... of (2/3) k (k^2 - 1) ln(k^2 + u) (Dirac field on the unit 4-sphere), local divergences removed; large u: u^2 ln u/6 + u ln u/3 + 11 ln u/180 - u^2/4 - u/3"""
    N = 400.5; g = lambda v: 2 / 3 * v * (v * v - 1); v = np.arange(2., N); P = lambda x: (lambda y: y * y / 2 * math.log(y) - y * y / 4 - (u + 1) * (y * math.log(y) - y))(x + u); D = N * N + u; L = math.log(D); g1, g2 = 2 * N * N - 2 / 3, 4 * N; l1, l2, l3 = 2 * N / D, 2 / D - 4 * N * N / D ** 2, -12 * N / D ** 2 + 16 * N ** 3 / D ** 3
    h1 = g1 * L + g(N) * l1; h3 = 4 * L + 3 * g2 * l1 + 3 * g1 * l2 + g(N) * l3; return float((g(v) * np.log(v * v + u)).sum() - (P(N * N) - P(2.25)) / 3 + h1 / 24 - 7 * h3 / 5760 - P(2.25) / 3)


def smooth(n): r2 = math.sqrt(3 * n / (8 * math.pi ** 2)); u = M * M * r2; return longwave(u) - (u * u / 6 + u / 3 + 11 / 180) * math.log(r2)


def fit(n, y, e, p): A = np.stack([n ** (1 - j / 2) for j in range(p)], 1) / e[:, None]; C = np.linalg.inv(A.T @ A); x = C @ A.T @ (y / e); return x, C, float(((y / e - A @ x) ** 2).sum())


def main():
    Z = np.load(OUT / 'sphere.npz'); C2 = np.load(OUT / 'controls.npz'); C1 = np.load(OUT.parent / 'EX-GC205/sphere.npz'); ns = np.array(NS, float); D = [Z[f'n{n}'][:, 1:] for n in NS]; ctl = [np.concatenate([C1[f'n{n}'][:, 1:5], C2[f'n{n}'][:, 1:5]]) for n in NS]
    o = dict(networks={n: len(x) for n, x in zip(NS, D)}, controls={n: len(x) for n, x in zip(NS, ctl)}, kappa={}); X = [x[:, 2:6] for x in D]
    Q = {}
    for c, k0 in (('built', 0), ('true', 6)):
        for r, q in (('r1', 0), ('r0.5', 1)): Q[f'{c} {r}'] = [x[:, k0 + q] - 4 * x[:, k0 + 5] for x in D]; Q[f'{c} {r} ln det K'] = [x[:, k0 + q] for x in D]
        Q[f'{c} scalar'] = [x[:, k0 + 3] + .5 * x[:, k0 + 5] for x in D]; Q[f'{c} ln V'] = [x[:, k0 + 5] for x in D]
    for r in ('r1', 'r0.5', 'scalar', 'ln V'): Q[f'true - built {r}'] = [a - b for a, b in zip(Q[f'true {r}'], Q[f'built {r}'])]
    full = {}
    for k, y in Q.items():
        A = np.concatenate([np.hstack([(x - x.mean(0)), (x - x.mean(0)) / n ** .5]) / n ** .5 for x, n in zip(X, ns)]); b = np.linalg.lstsq(A, np.concatenate([(v - v.mean()) / n ** .5 for v, n in zip(y, ns)]), rcond=None)[0]; B = [b[:4] + b[4:] / n ** .5 for n in ns]
        Y = np.array([(v - x @ w).mean() + c.mean(0) @ w for v, x, w, c in zip(y, X, B, ctl)]); e1 = np.array([(v - x @ w).std(ddof=1) / len(v) ** .5 for v, x, w in zip(y, X, B)]); e2 = np.array([(c @ w).std(ddof=1) / len(c) ** .5 for w, c in zip(B, ctl)]); e = np.hypot(e1, e2); add = 0.; f = k.split()
        if 'true - built' not in k and 'ln V' not in k:
            if 'scalar' in k: Y -= [smooth_scalar(n, M) for n in NS]; add = M * M * (math.log(M * M) - 1) / (192 * math.pi ** 2)
            else: Y -= [smooth(n) for n in NS]; add = M * M * (math.log(M * M) - 1) / (96 * math.pi ** 2)
        x, C, chi = fit(ns, Y, e, 4); x3, C3, chi3 = fit(ns[1:], Y[1:], e[1:], 3); x2, _, _ = fit(ns, Y, e, 3); o['kappa'][k] = dict(kappa=float(x[1] / IR + add), err=float(C[1, 1] ** .5 / IR), syst=float(abs(x3[1] - x[1]) / IR), chi2=chi, per_point=float(x[0]), three_term_from_192=[float(x3[1] / IR + add), float(C3[1, 1] ** .5 / IR)], three_term_chi2=chi3, means=Y.tolist(), mean_errors=e.tolist(), own_noise=e1.tolist()); full[k] = (x[1] / IR + add, C[1, 1] ** .5 / IR)
    K = o['kappa']; g = lambda k: (K[k]['kappa'], math.hypot(K[k]['err'], K[k]['syst'])); t, b, h = g('true r1'), g('built r1'), g('built r0.5'); d = g('true - built r1'); s = g('true scalar'); q = -t[0] / s[0]; o['sphere_over_shear'] = {r: [K[f'built {r}']['kappa'] / SHEAR[r], g(f'built {r}')[1] / abs(SHEAR[r])] for r in SHEAR}; o['scalars_per_fermion'] = q
    o['scores'] = dict(J1=bool(t[0] < -3 * t[1]), J2=bool(.7 <= b[0] / SHEAR['r1'] <= 1.3), J3=bool(.65 <= h[0] / SHEAR['r0.5'] <= 1.35), J4=bool(abs(d[0]) < .003), J5=bool(2 <= q <= 5)); (OUT / 'score.json').write_text(json.dumps(o, indent=1) + '\n')
    for k, v in K.items(): print('%-26s %9.5f +- %.5f (stat) %.5f (syst)  chi2 %.2f  3-term %.5f(%.5f) chi2 %.2f' % (k, v['kappa'], v['err'], v['syst'], v['chi2'], *v['three_term_from_192'], v['three_term_chi2']))
    print({k: o[k] for k in ('networks', 'controls', 'sphere_over_shear', 'scalars_per_fermion', 'scores')})


if __name__ == '__main__':
    for u in (3., 30., 300.): L = math.log(u); print('long-wave check', u, longwave(u) - (u * u * L / 6 + u * L / 3 + 11 / 180 * L - u * u / 4 - u / 3))
    main()
