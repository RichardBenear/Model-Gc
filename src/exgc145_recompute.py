"""EX-GC145 separate recompute.  CVM, our construction.
Different route for each scored number: exact rational PV weights (exgc144_recompute.pv_weights); continuum rho and
kappa in 3D by numerical proper-time integrals (not the closed forms); exponents by weighted least squares with
jackknife errors; sigma by jackknife and by median absolute deviation; plus W re-factorised with SuperLU for C3L16 k0
(rebuilt from its seed) against the stored values."""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, glob
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from math import gamma, pi
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import exgc144_recompute as R4
C = R4.C; MS = R4.MS; SC = (0.25, 0.354, 0.5, 0.707, 1.0, 1.414, 2.0)


def kappa3(s):
    f = lambda t: sum(c * np.exp(-(s * m) ** 2 * t) for c, m in zip(C, MS)) * t ** -1.5
    I = quad(f, 0, 1, limit=400, epsabs=1e-14)[0] + quad(f, 1, np.inf, limit=400)[0]
    return -0.5 * (4 * pi) ** -1.5 * (-2.0 / 3.0) * I


def rho3(s):
    # Gamma/V = (1/2) 2^3 (4 pi)^{-3/2} sum c int dt t^{-5/2} e^{-m^2 t}   (Gamma = W/2, W = -sum logdet)
    f = lambda t: sum(c * np.exp(-(s * m) ** 2 * t) for c, m in zip(C, MS)) * t ** -2.5
    I = quad(f, 0, 1, limit=400, epsabs=1e-14)[0] + quad(f, 1, np.inf, limit=400)[0]
    return 0.5 * 8 * (4 * pi) ** -1.5 * I


def main(r144=str(ROOT / 'results/EX-GC144/records'), r145=str(ROOT / 'results/EX-GC145/records'),
         out=str(ROOT / 'results/EX-GC145/EX-GC145_recompute.json')):
    ld = lambda p: {json.load(open(f))['k']: json.load(open(f)) for f in sorted(glob.glob(p))}
    a = ld(os.path.join(r144, 'A3L16_*.json')); b = ld(os.path.join(r145, 'C3L16_*.json')); ks = sorted(set(a) & set(b)); N = 4096
    out_ = dict(kappa3={str(s): kappa3(s) for s in SC}, rho3_cont={str(s): rho3(s) for s in SC}, points={}, scores={})
    P = {}
    for s in SC:
        g = np.array([R4.gam(dict(W=dict(a[k]['W'], **b[k]['W'])), s) for k in ks])
        sd, sde = R4.jack_sd(g); ell = 1 / (2 * kappa3(s))
        P[s] = dict(sigma=sd / np.sqrt(N), sigma_jse=sde / np.sqrt(N), sigma_mad=R4.mad_sd(g) / np.sqrt(N), rho=float(g.mean() / N))
        P[s]['alpha3'] = P[s]['sigma'] * ell ** 1.5; out_['points'][str(s)] = P[s]
    small = [s for s in SC if s <= 1.0]; x = np.log(small)
    def wls(y, rel):
        w = 1 / np.array(rel) ** 2; X = np.c_[np.ones_like(x), x]; cov = np.linalg.inv(X.T @ (w[:, None] * X)); bb = cov @ X.T @ (w * y)
        return float(bb[1]), float(np.sqrt(cov[1, 1]))
    rel = [P[s]['sigma_jse'] / P[s]['sigma'] for s in small]
    pa = wls(np.log([P[s]['alpha3'] for s in small]), rel); pr = float(np.polyfit(x, np.log([P[s]['rho'] for s in small]), 1)[0])
    q = P[0.25]['sigma'] / P[0.25]['rho'] / (P[1.0]['sigma'] / P[1.0]['rho'])
    qm = P[0.25]['sigma_mad'] / P[0.25]['rho'] / (P[1.0]['sigma_mad'] / P[1.0]['rho'])
    out_['scores'] = dict(H1=dict(value=q, mad=qm, score='pass' if 0.3 <= q <= 1.3 else 'FAIL'),
                          H2=dict(value=pr, score='pass' if 2.6 <= pr <= 3.4 else 'FAIL'),
                          H3=dict(value=pa[0], se=pa[1], score='pass' if 1.2 <= pa[0] <= 2.3 else 'FAIL'))
    c20 = ld(os.path.join(r145, 'C3L20_*.json'))
    if c20:
        g20 = np.array([R4.gam(r, 0.25) for r in c20.values()]); g16 = np.array([R4.gam(dict(W=b[k]['W']), 0.25) for k in ks])
        rr = (g20.std(ddof=1) / np.sqrt(8000)) / (g16.std(ddof=1) / np.sqrt(N)); out_['scores']['H4'] = dict(value=float(rr), score='pass' if 0.75 <= rr <= 1.33 else 'FAIL')
    if os.environ.get('GC145_SKIP_REFACTOR') != '1' and 0 in b:
        import exgc133e as G, exgc144_run as R
        U, cx, Ms, vol = R.build(3, 16, 0); ch = G._chol; G._chol = None
        try: Ws = G.W_fast(cx, Ms, [float(q) for q in b[0]['W']])
        finally: G._chol = ch
        out_['refactor_C3L16_k0'] = max(abs(Ws[float(q)] - v) / abs(v) for q, v in b[0]['W'].items())
    json.dump(out_, open(out, 'w'), indent=1); print(json.dumps(dict(scores=out_['scores'], refactor=out_.get('refactor_C3L16_k0'),
                                                                    rho3_cont=out_['rho3_cont'], kappa3=out_['kappa3']), indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:])
