from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'): os.environ[k]='1'
import sys, json, time; sys.path.insert(0,str(ROOT/'src'))
import numpy as np
import exgc104 as X, exgc116 as G, exgc126 as P
G.VR = P.VRp
out={}
for m in (0.1,0.6):
    for L in (12,16):
        t0=time.process_time()
        out[f"{m}_{L}"]={k:G.resp(m,L,[0,0,0,0],X.INV[k])['Pi'] for k in ('xx','xxyy','xy')}
        print(m,L,time.process_time()-t0,flush=True)
json.dump(out,open(str(ROOT)+'/results/EX-GC135/dev/uni_L12_16.json','w'))
