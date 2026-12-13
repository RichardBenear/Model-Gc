"""EX-GC146 separate recompute.  CVM, our construction.
Exact rational PV weights and numerical 8 pi G (exgc144_recompute); jackknife and MAD noise; weighted exponent fit;
SuperLU re-factorisation of D4L4 sample 0 (rebuilt from its seed) against the stored W (<= 1e-9)."""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, glob
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import exgc144_recompute as R4
SC = (0.5, 0.707, 1.0, 1.414)


def main(rec=str(ROOT / 'results/EX-GC146/records'), out=str(ROOT / 'results/EX-GC146/EX-GC146_recompute.json')):
    D = {}
    for f in sorted(glob.glob(os.path.join(rec, '*.json'))):
        r = json.load(open(f)); D.setdefault(r['L'], []).append(r)
    P = {}; o = dict(points={}, scores={})
    for L, rs in D.items():
        N = rs[0]['N']
        for s in SC:
            g = np.array([R4.gam(r, s) for r in rs]); sd, sde = R4.jack_sd(g); G8 = R4.eight_pi_G(s)
            P[(L, s)] = dict(sigma=sd / np.sqrt(N), jse=sde / np.sqrt(N), mad=R4.mad_sd(g) / np.sqrt(N), rho=float(g.mean() / N), alpha=G8 * sd / np.sqrt(N))
            o['points'][f"L{L}_s{s}"] = P[(L, s)]
    ss = (0.707, 1.0, 1.414)
    if all((5, s) in P for s in ss):
        x = np.log(ss); y = np.log([P[(5, s)]['alpha'] for s in ss]); w = 1 / np.array([P[(5, s)]['jse'] / P[(5, s)]['sigma'] for s in ss]) ** 2
        X = np.c_[np.ones(3), x]; cov = np.linalg.inv(X.T @ (w[:, None] * X)); b = cov @ X.T @ (w * y)
        q = float(np.polyfit(x, np.log([P[(5, s)]['sigma'] / P[(5, s)]['rho'] for s in ss]), 1)[0])
        o['scores'] = dict(F1=dict(value=float(b[1]), se=float(np.sqrt(cov[1, 1])), score='pass' if 1.6 <= b[1] <= 2.6 else 'FAIL'),
                           F2=dict(value=q, score='pass' if -0.1 <= q <= 0.6 else 'FAIL'),
                           F4=dict(value=P[(5, 1.0)]['alpha'], mad=R4.eight_pi_G(1.0) * P[(5, 1.0)]['mad'], score='pass' if 1.4 <= P[(5, 1.0)]['alpha'] <= 3 else 'FAIL'))
    if (4, 1.0) in P and (5, 1.0) in P:
        rr = P[(5, 1.0)]['sigma'] / P[(4, 1.0)]['sigma']; o['scores']['F3'] = dict(value=rr, score='pass' if 0.75 <= rr <= 1.33 else 'FAIL')
    f0 = Path(rec) / 'D4L4_000.json'
    if f0.exists() and os.environ.get('GC146_SKIP_REFACTOR') != '1':
        import exgc133e as G, exgc144_run as R
        r = json.load(open(f0)); U, cx, Ms, vol = R.build(4, 4, 0); ch = G._chol; G._chol = None
        try: Ws = G.W_fast(cx, Ms, [float(q) for q in r['W']])
        finally: G._chol = ch
        o['refactor_D4L4_0'] = max(abs(Ws[float(q)] - v) / abs(v) for q, v in r['W'].items())
    json.dump(o, open(out, 'w'), indent=1); print(json.dumps(dict(scores=o['scores'], refactor=o.get('refactor_D4L4_0')), indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:])
