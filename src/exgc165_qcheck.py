"""EX-GC165 post hoc (unscored): Pi(q) at q 0.1-0.5 vs the gradient expansion Pi0 + Z q^2, n = 16."""
import os
for k in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[k] = "1"
import sys;sys.path.insert(0,'src');import numpy as np,json,exgc165 as X
S0=json.load(open('results/EX-GC165/exgc165_stage0.json'))
G=X.Grid()
out=[]
for th in (np.pi,np.pi/4,np.pi/16):
    r=next(r for r in S0['rows'] if r['n']==16 and abs(r['theta']-th)<1e-9)
    for q in (0.1,0.2,0.3,0.5):
        P=X.Pi_tot(G,16,th,q);pred=r['Pi0']+r['Z']*q*q
        out.append((round(th/np.pi,4),q,P,pred,P/pred))
        print(out[-1],flush=True)
json.dump(out,open('results/EX-GC165/exgc165_qcheck.json','w'),indent=1)
