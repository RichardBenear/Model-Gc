"""EX-GC146 scorer (forecasts frozen in spec/EX-GC146_plan.md).  CVM, our construction.
Gamma = (1/2) sum c_i W(s m_i); sigma = sd(Gamma)/sqrt(N); rho = mean Gamma/N; alpha = 8 pi G sigma with
8 pi G = 1094.5455 / s^2 (continuum heat kernel, EX-GC144)."""
import sys, json, glob, os
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
MS = np.array([1.0, 1.3, 1.6, 1.9]); A = np.vstack([np.ones(4), MS ** 2, MS ** 4]); C = np.r_[1.0, np.linalg.solve(A[:, 1:], -A[:, 0])]
SC = (0.5, 0.707, 1.0, 1.414); G8 = lambda s: 1094.5455563 / s ** 2; NB = 2000; RNG = np.random.default_rng(146)


def gam(r, s):
    W = r['W']; return 0.5 * float(C @ np.array([W[next(k for k in W if abs(float(k) - round(s * m, 6)) < 1e-6)] for m in MS]))


def main(rec=str(ROOT / 'results/EX-GC146/records'), out=str(ROOT / 'results/EX-GC146/EX-GC146_results.json')):
    D = {}
    for f in sorted(glob.glob(os.path.join(rec, '*.json'))):
        r = json.load(open(f)); D.setdefault(r['L'], []).append(r)
    P = {}
    for L, rs in D.items():
        N = rs[0]['N']
        for s in SC:
            g = np.array([gam(r, s) for r in rs]); idx = RNG.integers(0, len(g), (NB, len(g)))
            bsig = g[idx].std(axis=1, ddof=1) / np.sqrt(N); brho = g[idx].mean(axis=1) / N
            sig = g.std(ddof=1) / np.sqrt(N); rho = g.mean() / N
            P[(L, s)] = dict(n=len(g), sigma=sig, sigma_se=float(bsig.std()), rho=rho, ratio=sig / rho, alpha=G8(s) * sig,
                             alpha_se=G8(s) * float(bsig.std()), _b=bsig, _br=brho)
    F = {}; x = np.log([0.707, 1.0, 1.414])
    if all((5, s) in P for s in (0.707, 1.0, 1.414)):
        sl = lambda v: float(np.polyfit(x, np.log(v), 1)[0])
        pa = sl([P[(5, s)]['alpha'] for s in (0.707, 1.0, 1.414)]); pq = sl([P[(5, s)]['ratio'] for s in (0.707, 1.0, 1.414)])
        bpa = [sl([G8(s) * P[(5, s)]['_b'][i] for s in (0.707, 1.0, 1.414)]) for i in range(NB)]
        F['F1'] = dict(desc='alpha exponent over s .707-1.414 at L5 in [1.6, 2.6]', value=pa, se=float(np.std(bpa)), score='pass' if 1.6 <= pa <= 2.6 else 'FAIL')
        F['F2'] = dict(desc='sigma/rho exponent over s .707-1.414 at L5 in [-0.1, 0.6]', value=pq, score='pass' if -0.1 <= pq <= 0.6 else 'FAIL')
        a1 = P[(5, 1.0)]['alpha']; F['F4'] = dict(desc='alpha(s 1, L5) in [1.4, 3.0]', value=a1, se=P[(5, 1.0)]['alpha_se'], score='pass' if 1.4 <= a1 <= 3.0 else 'FAIL')
        # reading: s at which alpha = 0.015 by power-law extrapolation from s 1 with the measured exponent
        F['reading_s_star'] = float(np.exp(np.log(0.015 / a1) / pa)) if pa > 0 else None
    if (4, 1.0) in P and (5, 1.0) in P:
        rr = P[(5, 1.0)]['sigma'] / P[(4, 1.0)]['sigma']; F['F3'] = dict(desc='sigma(s 1) L5/L4 in [0.75, 1.33]', value=rr, score='pass' if 0.75 <= rr <= 1.33 else 'FAIL')
    res = dict(points={f"L{L}_s{s}": {k: v for k, v in p.items() if not k.startswith('_')} for (L, s), p in sorted(P.items())}, forecasts=F,
               cpu_core_h=sum(r['cpu_s'] for rs in D.values() for r in rs) / 3600, cholmod_all=all(r.get('cholmod') for rs in D.values() for r in rs))
    json.dump(res, open(out, 'w'), indent=1); print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:])
