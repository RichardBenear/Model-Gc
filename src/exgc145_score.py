"""EX-GC145 scorer (forecasts frozen in spec/EX-GC145_plan.md).  CVM, our construction.
Combines EX-GC144 A3L16 records (s 0.5, 1, 2) with EX-GC145 C3L16 (s 0.25, 0.354, 0.707, 1.414) on the same 40 samples.
Gamma = (1/2) sum c_i W(s m_i); sigma = sd(Gamma)/sqrt(N); rho = mean Gamma/N; in 3D, ell = 8 pi G_3 (a length) and
alpha_3 = sigma (ell/a)^{3/2}; continuum: rho_c = 0.0122160 s^3, 1/(16 pi G_3) = 7.6735e-4 s (heat kernel, a1 = -2/3)."""
import sys, json, glob, os
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
MS = np.array([1.0, 1.3, 1.6, 1.9]); A = np.vstack([np.ones(4), MS ** 2, MS ** 4]); C = np.r_[1.0, np.linalg.solve(A[:, 1:], -A[:, 0])]
SC = (0.25, 0.354, 0.5, 0.707, 1.0, 1.414, 2.0); RHO1 = 0.0122160; KAP1 = 7.6735e-4
ELL = lambda s: 1.0 / (2 * KAP1 * s)
RNG = np.random.default_rng(145); NB = 2000


def gam(r, s):
    W = r['W']; return 0.5 * float(C @ np.array([W[next(k for k in W if abs(float(k) - round(s * m, 6)) < 1e-6)] for m in MS]))


def load(pat):
    D = {}
    for f in sorted(glob.glob(pat)):
        r = json.load(open(f)); D[r['k']] = r
    return D


def main(r144=str(ROOT / 'results/EX-GC144/records'), r145=str(ROOT / 'results/EX-GC145/records'),
         out=str(ROOT / 'results/EX-GC145/EX-GC145_results.json')):
    a = load(os.path.join(r144, 'A3L16_*.json')); b = load(os.path.join(r145, 'C3L16_*.json')); ks = sorted(set(a) & set(b))
    rec = {k: dict(a[k]['W'], **b[k]['W']) for k in ks}; N = 16 ** 3
    G = {s: np.array([gam(dict(W=rec[k]), s) for k in ks]) for s in SC}
    P = {}
    for s in SC:
        g = G[s]; sig = g.std(ddof=1) / np.sqrt(N); rho = g.mean() / N
        bs = np.array([RNG.choice(len(g), len(g)) for _ in range(NB)])
        bsig = np.array([g[i].std(ddof=1) for i in bs]) / np.sqrt(N); brho = np.array([g[i].mean() for i in bs]) / N
        P[s] = dict(n=len(g), sigma=sig, sigma_se=float(bsig.std()), rho=rho, rho_cont=RHO1 * s ** 3, ratio=sig / rho,
                    ratio_se=float((bsig / brho).std()), alpha3=sig * ELL(s) ** 1.5, _b=bsig, _br=brho)
    small = [s for s in SC if s <= 1.0]; x = np.log(small)
    fit = lambda y: float(np.polyfit(x, y, 1)[0])
    pa = fit(np.log([P[s]['alpha3'] for s in small])); pr = fit(np.log([P[s]['rho'] for s in small]))
    pq = fit(np.log([P[s]['ratio'] for s in small]))
    bpa = [fit(np.log([P[s]['_b'][i] * ELL(s) ** 1.5 for s in small])) for i in range(NB)]
    bpq = [fit(np.log([P[s]['_b'][i] / P[s]['_br'][i] for s in small])) for i in range(NB)]
    F = {}
    q = P[0.25]['ratio'] / P[1.0]['ratio']
    F['H1'] = dict(desc='sigma/rho at s 0.25 over s 1 in [0.3, 1.3]', value=q, slope=pq, slope_se=float(np.std(bpq)),
                   score='pass' if 0.3 <= q <= 1.3 else 'FAIL')
    F['H2'] = dict(desc='rho exponent over s 0.25-1 in [2.6, 3.4]', value=pr, score='pass' if 2.6 <= pr <= 3.4 else 'FAIL')
    F['H3'] = dict(desc='alpha_3 exponent over s 0.25-1 in [1.2, 2.3]', value=pa, se=float(np.std(bpa)),
                   score='pass' if 1.2 <= pa <= 2.3 else 'FAIL')
    box = {}
    for tag, L in (('C3L12', 12), ('C3L20', 20)):
        D = load(os.path.join(r145, f'{tag}_*.json'))
        if D:
            g = np.array([gam(r, 0.25) for r in D.values()]); NL = L ** 3
            box[str(L)] = dict(n=len(g), sigma=float(g.std(ddof=1) / np.sqrt(NL)), rho=float(g.mean() / NL))
    box['16'] = dict(n=P[0.25]['n'], sigma=P[0.25]['sigma'], rho=P[0.25]['rho'])
    if '20' in box:
        rr = box['20']['sigma'] / box['16']['sigma']
        F['H4'] = dict(desc='sigma(s 0.25) L20/L16 in [0.75, 1.33]', value=rr, score='pass' if 0.75 <= rr <= 1.33 else 'FAIL')
    res = dict(points={str(s): {k: v for k, v in P[s].items() if not k.startswith('_')} for s in SC}, box_s025=box,
               forecasts=F, samples=len(ks),
               cpu_core_h=sum(r['cpu_s'] for f in glob.glob(os.path.join(r145, '*.json')) for r in [json.load(open(f))]) / 3600)
    json.dump(res, open(out, 'w'), indent=1); print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:])
