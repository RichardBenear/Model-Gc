"""EX-GC141 recompute (separate path; written after the run started, before results were reported).
1) independent re-scoring of the raw records (own code, not exgc141_score);
2) rebuild of sample 0 of T4, Z4, T5, Z5 from its seed, ln|det| by DENSE slogdet instead of sparse LU, compared with
   the record.  Shared dependencies: the construction (exgc139 / exgc137b) and the seeds/points of the driver.
  python src/exgc141_recompute.py  -> results/EX-GC141/EX-GC141_recompute.json"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np, exgc137 as A, exgc137b as B, exgc139 as N, exgc141_run as R
REC = ROOT / 'results/EX-GC141/records'
w4 = np.linalg.solve(np.array([[1, 1, 1, 1], [0, .36, .81, 1.44], [0, .36 ** 2, .81 ** 2, 1.44 ** 2], [1, 0, 0, 0]]), [0, 0, 0, 1])
w3 = np.linalg.solve(np.array([[1, 1, 1], [.36, .81, 1.44], [1, 0, 0]]), [0, 0, 1])


def rescore():
    out = {}
    for p in sorted(REC.glob('*.json')):
        r = json.loads(p.read_text())
        if r['tag'] == 'gate' or 'error' in r: continue
        t = out.setdefault(r['tag'], dict(maxD=0.0, maxP4=0.0, maxP3=0.0, meanD=[], n=0, inc=0))
        bad = any(o[b]['inc'] for o in r['out'].values() for b in ('curved', 'flat'))
        if bad: t['inc'] += 1; continue
        t['n'] += 1
        for o in r['out'].values():
            D = np.array([o['F'][k] - o['Fflat'][k] for k in sorted(o['F'], key=float)])
            t['maxD'] = max(t['maxD'], float(np.abs(D).max())); t['maxP4'] = max(t['maxP4'], abs(float(w4 @ D)))
            t['maxP3'] = max(t['maxP3'], abs(float(w3 @ D[1:]))); t['meanD'].append(float(np.abs(D).mean()))
    for t in out.values(): t['meanD'] = float(np.mean(t['meanD'])) if t['meanD'] else None
    return out


def rebuild(tag, s=0):
    p = {q[0]: q for q in R.POINTS}[tag]; _, L, kind, eps, ns, eng, _, sb = p
    rng = np.random.default_rng(sb + s); Yf = rng.random((rng.poisson(L ** 4), 4)) * L
    rec = json.loads((REC / R.name((tag, s))).read_text())['out']; res = {}
    for e in (eps, -eps):
        met = B.Metric(kind, eps=e, L=L, d=4, n=1); X = met.remap(Yf)
        C = N.Curved(X, met, L, ns=ns); C0 = N.Curved(met.phi(X) % L, B.Metric('flat', L=L, d=4), L, ns=ns)
        for m in R.MS:
            Fd, F0d = A.logdet_dense(C.operator(m)), A.logdet_dense(C0.operator(m)); o = rec[str(e)]
            res[f'{e}_{m}'] = dict(dF=abs(Fd - o['F'][str(m)]), dF0=abs(F0d - o['Fflat'][str(m)]), D_dense=Fd - F0d,
                                   D_rec=o['F'][str(m)] - o['Fflat'][str(m)])
    return res


if __name__ == '__main__':
    out = dict(rescore=rescore()); print(json.dumps(out['rescore'], indent=1))
    out['rebuild'] = {t: rebuild(t) for t in ('T4', 'Z4', 'T5', 'Z5')}
    for t, v in out['rebuild'].items():
        print(t, 'max |dF| %.2e' % max(max(x['dF'], x['dF0']) for x in v.values()),
              'max |D_dense - D_rec| %.2e' % max(abs(x['D_dense'] - x['D_rec']) for x in v.values()))
    (ROOT / 'results/EX-GC141/EX-GC141_recompute.json').write_text(json.dumps(out, indent=1) + '\n')
