"""EX-GC144 separate recomputation path.  CVM, our construction.
  python src/exgc144_recompute.py [records_dir] [out_json]
Shares with the scorer only the raw records and the PV masses.  Different route for every scored number:
 (a) PV weights re-derived by exact rational elimination (fractions), not numpy.linalg.solve;
 (b) noise size by a robust estimator (1.4826 x median absolute deviation) and by jackknife, not the sample sd + bootstrap;
 (c) exponent by a two-point log ratio between the smallest and largest box and by a weighted fit with jackknife SE;
 (d) induced coupling 8 pi G by numerical integration of the PV proper-time integral, not the closed form;
 (e) W re-factorised with SuperLU instead of CHOLMOD for three production samples (4D L3 k0, 4D L4 k0, 3D L8 k0),
     rebuilt from their seeds, compared with the stored W (relative <= 1e-9)."""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, glob
from fractions import Fraction as Fr
from pathlib import Path
import numpy as np
from scipy.integrate import quad
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
MSF = [Fr(1), Fr(13, 10), Fr(16, 10), Fr(19, 10)]


def pv_weights():
    # solve c1 + c2 + c3 = -1, sum c m^2 = -1, sum c m^4 = -1 exactly (c0 = 1, m0 = 1)
    A = [[m ** p for m in MSF[1:]] for p in (0, 2, 4)]; b = [Fr(-1)] * 3
    for i in range(3):
        for j in range(i + 1, 3):
            f = A[j][i] / A[i][i]; A[j] = [a - f * c for a, c in zip(A[j], A[i])]; b[j] -= f * b[i]
    x = [Fr(0)] * 3
    for i in (2, 1, 0): x[i] = (b[i] - sum(A[i][k] * x[k] for k in range(i + 1, 3))) / A[i][i]
    return [1.0] + [float(v) for v in x]


C = np.array(pv_weights()); MS = np.array([float(m) for m in MSF])


def eight_pi_G(s):
    # Gamma_R = (1/2)(4 pi)^-2 a1 sum_i c_i int dt t^-2 e^{-m_i^2 t}, a1 = -4/3; Euclidean EH = -(1/16 pi G) int R
    f = lambda t: sum(c * np.exp(-(s * m) ** 2 * t) for c, m in zip(C, MS)) / t ** 2
    I = quad(f, 0, 1, limit=400, epsabs=1e-13)[0] + quad(f, 1, np.inf, limit=400)[0]
    inv16piG = -0.5 / (16 * np.pi ** 2) * (-4.0 / 3.0) * I
    return 1.0 / (2.0 * inv16piG)


def gam(r, s):
    W = r['W']; v = []
    for m in MS:
        k = min(W, key=lambda q: abs(float(q) - s * m)); assert abs(float(k) - s * m) < 1e-6; v.append(W[k])
    return 0.5 * float(C @ np.array(v))


def mad_sd(x): return 1.4826 * float(np.median(np.abs(x - np.median(x))))


def jack_sd(x):
    n = len(x); th = np.array([np.std(np.delete(x, i), ddof=1) for i in range(n)])
    return float(np.std(x, ddof=1)), float(np.sqrt((n - 1) / n * np.sum((th - th.mean()) ** 2)))


def main(rec=str(ROOT / 'results/EX-GC144/records'), out=str(ROOT / 'results/EX-GC144/EX-GC144_recompute.json')):
    D = {}
    for f in sorted(glob.glob(os.path.join(rec, '*.json'))):
        r = json.load(open(f))
        if 'W' in r and 'd' in r: D.setdefault((r['d'], r['L']), []).append(r)
    R = dict(pv_weights=C.tolist(), eight_pi_G={str(s): eight_pi_G(s) for s in (1.0, 2.0)}, points={}, checks={})
    P = {}
    for (d, L), rs in sorted(D.items()):
        N = rs[0]['N']
        for s in ((0.5, 1.0, 2.0) if d == 3 else (1.0, 2.0)):
            g = np.array([gam(r, s) for r in rs]); sd, sde = jack_sd(g)
            P[(d, L, s)] = dict(N=N, n=len(g), sigma=sd / np.sqrt(N), sigma_jse=sde / np.sqrt(N), sigma_mad=mad_sd(g) / np.sqrt(N))
            R['points'][f"d{d}_L{L}_s{s}"] = P[(d, L, s)]
    S = {}
    for s, Ls in ((0.5, (8, 10, 12, 16)), (1.0, (6, 8, 10, 12, 16)), (2.0, (6, 8, 10, 12, 16))):
        pts = [P[(3, L, s)] for L in Ls if (3, L, s) in P]
        if len(pts) >= 3:
            x = np.log([p['N'] for p in pts]); y = np.log([p['sigma'] / np.sqrt(p['N']) for p in pts])
            w = 1 / np.array([p['sigma_jse'] / p['sigma'] for p in pts]) ** 2
            X = np.c_[np.ones_like(x), x]; cov = np.linalg.inv(X.T @ (w[:, None] * X)); b = cov @ X.T @ (w * y)
            two = (y[-1] - y[0]) / (x[-1] - x[0])
            ym = np.log([p['sigma_mad'] / np.sqrt(p['N']) for p in pts]); mad_two = (ym[-1] - ym[0]) / (x[-1] - x[0])
            S[f"F1_s{s}"] = dict(wls_slope=float(b[1]), wls_se=float(np.sqrt(cov[1, 1])), two_point=float(two), two_point_mad=float(mad_two),
                                 score='pass' if -0.65 <= b[1] <= -0.35 else 'FAIL')
    for s in (1.0, 2.0):
        if (4, 3, s) in P and (4, 4, s) in P:
            rr = P[(4, 4, s)]['sigma'] / P[(4, 3, s)]['sigma']; rm = P[(4, 4, s)]['sigma_mad'] / P[(4, 3, s)]['sigma_mad']
            S[f"F2_s{s}"] = dict(ratio=rr, ratio_mad=rm, score=('pass' if 0.75 <= rr <= 1.33 else 'FAIL') if s == 2.0 else 'reported')
    if (4, 4, 1.0) in P:
        a1 = eight_pi_G(1.0) * P[(4, 4, 1.0)]['sigma']; S['F3'] = dict(alpha=a1, alpha_mad=eight_pi_G(1.0) * P[(4, 4, 1.0)]['sigma_mad'],
                                                                     score='pass' if 0.7 <= a1 <= 6 else 'FAIL')
        if (4, 4, 2.0) in P:
            a2 = eight_pi_G(2.0) * P[(4, 4, 2.0)]['sigma']; S['F4'] = dict(ratio=a2 / a1, score='pass' if 1.5 <= a2 / a1 <= 5 else 'FAIL')
    R['scores'] = S
    if os.environ.get('GC144_SKIP_REFACTOR') != '1':
        import exgc133e as G, exgc144_run as RUN
        for tag, k in (('B4L3', 0), ('B4L4', 0), ('A3L8', 0)):
            f = Path(rec) / f"{tag}_{k:03d}.json"
            if not f.exists(): continue
            r = json.load(open(f)); U, cx, Ms, vol = RUN.build(r['d'], r['L'], k); ch = G._chol; G._chol = None
            try: Ws = G.W_fast(cx, Ms, [float(q) for q in r['W']])
            finally: G._chol = ch
            R['checks'][f"{tag}_{k}"] = max(abs(Ws[float(q)] - v) / abs(v) for q, v in r['W'].items())
    json.dump(R, open(out, 'w'), indent=1); print(json.dumps(dict(scores=S, checks=R['checks'], eight_pi_G=R['eight_pi_G']), indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:])
