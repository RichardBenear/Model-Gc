"""EX-GC134 development probe (not scored, not the study's quantities): how fast the mapped transverse grid of the GC129
planar engine converges. Uniform-cell vacuum energies per site (C2.W_uniform, design A, Lz 64, a 0.9) on the flat metric
and on uniform TT and CN strains of 0.05, for Lt = 8 ... 40. Used only to state the expected order of convergence and to
choose the grid sequence in spec/EX-GC134_plan.md. CVM, our construction.
  python src/exgc134_dev.py run 8,10,12,...   |   python src/exgc134_dev.py summary"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc129 as K, exgc127s2c as C2, exgc108 as Z
OUT = K.ROOT / 'results/EX-GC134'; F = OUT / 'dev_flatconv.json'
CASES = (('flat', 0.0), ('tt', 0.05), ('CN', 0.05), ('CN', -0.05))


def job(a):
    lab, f, lt = a; t0 = time.process_time(); g = np.eye(4) if lab == 'flat' else K.KINDS[lab](f)
    W = C2.W_uniform(g, K.LZ, lt, K.FL, a=K.AM) / (K.LZ * lt ** 3)
    return dict(label=lab, f=f, Lt=lt, W=W.tolist(), cpu_s=time.process_time() - t0)


def summary():
    R = json.loads(F.read_text())['records']; d = {(r['label'], r['f'], r['Lt']): np.array(r['W']) for r in R}
    w = np.array(R[0]['weights']); L = sorted({r['Lt'] for r in R}); top = L[-1]
    Q = {'light flavour (m 0.1), flat': lambda lt: d[('flat', 0.0, lt)][0],
         'balanced, flat': lambda lt: w @ d[('flat', 0.0, lt)],
         'balanced, CN uniform curvature': lambda lt: w @ (d[('CN', 0.05, lt)] + d[('CN', -0.05, lt)] - 2 * d[('flat', 0.0, lt)]),
         'balanced, TT uniform strain': lambda lt: w @ (d[('tt', 0.05, lt)] - d[('flat', 0.0, lt)])}
    out = {}
    for n, fn in Q.items():
        v = {lt: fn(lt) for lt in L}; out[n] = {str(lt): dict(value=v[lt], rel_err_vs_top=(v[lt] - v[top]) / abs(v[top])) for lt in L}
    return out


if __name__ == '__main__':
    if sys.argv[1] == 'run':
        LT = [int(x) for x in sys.argv[2].split(',')]; old = json.loads(F.read_text())['records'] if F.exists() else []
        have = {(r['label'], r['f'], r['Lt']) for r in old}; todo = [(l, f, lt) for lt in LT for l, f in CASES if (l, f, lt) not in have]
        with Pool(int(os.environ.get('MODELG_WORKERS', 4))) as p:
            for r in p.imap_unordered(job, todo): r['weights'] = [w for _, w in K.FL]; old.append(r); print(r['label'], r['f'], r['Lt'], round(r['cpu_s'], 1), flush=True)
        OUT.mkdir(parents=True, exist_ok=True); F.write_text(json.dumps(dict(records=old, meta=Z.meta()), indent=0) + '\n')
    else:
        s = summary(); (OUT / 'dev_flatconv_summary.json').write_text(json.dumps(s, indent=1) + '\n')
        for n, v in s.items(): print(n); [print('  Lt', lt, '%.3e' % x['rel_err_vs_top']) for lt, x in v.items()]
