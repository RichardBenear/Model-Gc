"""EX-GC147 Stage 0 separate recompute: for chosen box-4 records, rebuild every channel at 0, +-delta with the FULL
exgc139 construction (not the fast build), take ln|det| by dense slogdet (not sparse LU), and recompute P; compare with
the record's exact_P and stochastic mean.  Shared dependencies: exgc139/exgc137b geometry and operator, metric
classes, seeds.  CVM, our construction.   python src/exgc147_recompute.py S [S ...]"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, time
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np
import exgc139 as N, exgc147_run as R, exgc147_ledger as LG


def main(ss):
    t0 = time.process_time(); out = {}
    for s in ss:
        L = 4; rng = np.random.default_rng(R.seed(L, s)); Y = rng.random((rng.poisson(L ** 4), 4)) * L; M = R.mets(L); F = {}
        C0 = N.Curved(Y, M['cos'](0.0), L); f0 = {m: np.linalg.slogdet(C0.operator(m).toarray())[1] for m, _ in R.PV}
        for ch in M:
            fp = {}
            for e in (R.DL, -R.DL):
                C = N.Curved(Y, M[ch](e), L); fp[e] = {m: np.linalg.slogdet(C.operator(m).toarray())[1] for m, _ in R.PV}
            F[ch] = sum(c * (fp[R.DL][m] + fp[-R.DL][m] - 2 * f0[m]) / R.DL ** 2 for m, c in R.PV)
        P = F['cos'] + F['sin'] - F['uni']; rec = json.loads((R.REC / R.name((L, s))).read_text())['out']
        out[s] = dict(P_recompute=P, channels=F, P_record_exact=rec['exact_P'], P_record_stoch=float(np.mean([q['P'] for q in rec['reps']])),
                      diff=P - rec['exact_P'])
        print(s, out[s], flush=True)
    cpu = time.process_time() - t0; LG.add('recompute', cpu)
    (ROOT / 'results/EX-GC147/stage0/recompute.json').write_text(json.dumps(dict(out=out, cpu_s=cpu), indent=1) + '\n')


if __name__ == '__main__': main([int(x) for x in sys.argv[1:]])
