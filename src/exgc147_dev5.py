"""EX-GC147 development: probe noise of the phase-pair combination (cos + sin - uniform) with the SAME probes for all
three channels and all flavours, plain probes and distance-1 colouring, vs exact LU.  CVM, our construction.
Usage: python src/exgc147_dev5.py L n seed nplain"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, time
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np, scipy.sparse.linalg as sl
import exgc137 as A, exgc137b as B, exgc139 as N, exgc147_dev4 as D4, exgc147_dev2 as D2
PV = D4.PV; DL = D4.DL; d = 4


def main(L, n, seed, npl):
    rng = np.random.default_rng(seed); Y = rng.random((rng.poisson(L ** d), d)) * L; out = dict(L=L, n=n, seed=seed, N=len(Y)); t0 = time.process_time()
    mk = {'cos': lambda e: B.Metric('tt1', eps=e, n=n, L=L, d=d), 'sin': lambda e: D4.Shifted(e, n, L), 'uni': D4.uniform}
    Cs = {ch: {e: N.Curved(Y, mk[ch](e), L) for e in (DL, -DL)} for ch in mk}; C0 = N.Curved(Y, mk['cos'](0.0), L)
    lus, K1, K2, ex = [], {ch: [] for ch in mk}, {ch: [] for ch in mk}, {ch: 0.0 for ch in mk}
    for m, c in PV:
        K0 = C0.operator(m); F0 = A.logdet(K0); lus.append(sl.splu(K0.tocsc(), permc_spec='COLAMD'))
        for ch in mk:
            Kp, Km = Cs[ch][DL].operator(m), Cs[ch][-DL].operator(m)
            ex[ch] += c * (A.logdet(Kp) + A.logdet(Km) - 2 * F0) / DL ** 2; K1[ch].append((Kp - Km) / (2 * DL)); K2[ch].append((Kp + Km - 2 * K0) / DL ** 2)
    out['exact'] = ex; out['exact_comb'] = ex['cos'] + ex['sin'] - ex['uni']; M4 = 4 * C0.N; r2 = np.random.default_rng(seed + 11)
    Z = (r2.integers(0, 2, (M4, npl)) * 2 - 1).astype(complex); q = {ch: D2.est(lus, K1[ch], K2[ch], Z) for ch in mk}; qc = q['cos'] + q['sin'] - q['uni']
    out['plain_sd_per_probe'] = {ch: float(q[ch].std(ddof=1)) for ch in mk}; out['plain_sd_per_probe']['comb'] = float(qc.std(ddof=1)); out['plain_mean_comb'] = float(qc.mean())
    col = D2.colours(C0, 1); nc = int(col.max() + 1); reps = []
    for rep in range(6):
        Z = np.zeros((M4, 4 * nc), complex); ph = r2.integers(0, 2, C0.N) * 2 - 1.0
        for s in range(4): Z[4 * np.arange(C0.N) + s, 4 * col + s] = ph
        reps.append({ch: float(D2.est(lus, K1[ch], K2[ch], Z).sum()) for ch in mk})
    for ch in list(mk) + ['comb']:
        v = np.array([r['cos'] + r['sin'] - r['uni'] if ch == 'comb' else r[ch] for r in reps]); out[f'colour1_{ch}'] = dict(sd=float(v.std(ddof=1)), mean=float(v.mean()))
    out['ncol1'] = nc; out['cpu_s'] = time.process_time() - t0
    print(json.dumps(out, indent=1)); (ROOT / 'results/EX-GC147/dev' / f'dev5_L{L}_n{n}_s{seed}.json').write_text(json.dumps(out, indent=1) + '\n')


if __name__ == '__main__':
    a = sys.argv[1:]; main(int(a[0]), int(a[1]), int(a[2]), int(a[3]))
