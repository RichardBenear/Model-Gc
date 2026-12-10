from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'): os.environ[k]='1'
import sys, json, time; sys.path.insert(0,str(ROOT/'src'))
import numpy as np
from multiprocessing import Pool
import exgc135 as C, exgc132 as K
ES = K.ES[:6]; PR = [(a,b) for a in range(4) for b in range(a,4)] + [(4,4),(4,5),(5,5)]
k = 0.1; Q = -1j*k + 0.18*k
def job(a):
    m, L = a; t0=time.process_time(); P = C.respBc(m, L, [k,0,0,Q], ES, pairs=PR)
    return dict(m=m, L=L, P_re=P.real.tolist(), P_im=P.imag.tolist(), cpu=time.process_time()-t0)
if __name__=='__main__':
    J=[(m,L) for L in (20,16,12) for m in (0.1,0.6)]
    with Pool(4) as p:
        for r in p.imap_unordered(job,J):
            open(f"{ROOT}/results/EX-GC135/dev/probe_m{r['m']}_L{r['L']}.json",'w').write(json.dumps(r)); print(r['m'],r['L'],r['cpu'],flush=True)
