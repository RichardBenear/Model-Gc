"""EX-GC134 post hoc (logged before running, not scored): linear engine at L 24 for TT and CN, to see whether C6's 0.01
kappa_CN offset between planar Lt 20 and linear L 20 is the linear engine's own grid. CVM, our construction."""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc129 as K, exgc116 as G, exgc126 as P, exgc108 as Z, exgc134 as M


def lin(j):
    lab, m, q, L = j; t0 = time.process_time(); old = G.VR; G.VR = P.VRp
    try: r = G.resp(m, L, [q, 0, 0, 0], np.array(M.POL[lab], float), a=K.AM)
    finally: G.VR = old
    return dict(label=lab, m=m, q=q, L=L, resp=r, cpu_s=time.process_time() - t0)


if __name__ == '__main__':
    J = [(lab, m, q, 24) for lab in ('tt', 'CN') for m, _ in K.FL for q in (M.QZ, 0.0)]
    with Pool(4) as p: R = p.map(lin, J)
    d = {(r['label'], r['m'], r['q']): r['resp']['Pi'] for r in R}; w = dict(K.FL)
    dPi = {lab: sum(w[m] * (d[(lab, m, M.QZ)] - d[(lab, m, 0.0)]) for m in w) for lab in ('tt', 'CN')}
    l20 = json.loads((M.OUT / 'linear_reference.json').read_text())
    out = dict(L=24, kCN_L24=dPi['CN'] / dPi['tt'], kCN_L20=l20['kappa']['CN'], K_L24=dPi['tt'] / (4 * np.sin(M.QZ / 2) ** 2),
               K_L20=l20['K_ref'], per_job=R, cpu_s=sum(r['cpu_s'] for r in R), meta=Z.meta())
    (M.OUT / 'posthoc_linear_L24.json').write_text(json.dumps(out, indent=1, default=float) + '\n')
    print({k: v for k, v in out.items() if k != 'per_job'})
