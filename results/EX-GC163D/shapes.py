"""Independent shape and volume controls for GC163D. Run alongside or after run.py."""
import sys,os,time,json
from pathlib import Path
sys.path.insert(0,os.getenv('ADIR','../EX-GC163A'))
import gc163a as A
import numpy as np
A.L=6
# Post-launch robustness fix: retry failed hulls under orthogonal changes
# of basis only. Keep all GC163A tolerances and test two successes.
original=A.cell
retries=[]
def robust(r):
    try:
        return original(r)
    except AssertionError:
        rng=np.random.default_rng(163)
        ok=[]
        for trial in range(12):
            O=np.linalg.qr(rng.normal(size=(4,4)))[0]
            try: v,q,nb,rmax=original(r@O)
            except AssertionError: continue
            ok.append((v,O@q@O.T,nb,rmax))
            if len(ok)==2:
                a,b=ok
                dv=abs(a[0]/b[0]-1)
                dq=np.linalg.norm(a[1]-b[1])/np.linalg.norm(a[1])
                assert dv<1e-9 and dq<1e-9 and set(a[2])==set(b[2])
                retries.append(dict(tag=tag,k=k,count=len(r),dv=dv,dq=dq,radius=rmax))
                print('hull retry',s,retries[-1],flush=True)
                return a
        raise
A.cell=robust
p=Path('cache')
p.mkdir(exist_ok=True)
for s in range(6):
    if (p/f'shape{s}.json').exists(): continue
    if sum(json.loads(q.read_text())['cpu'] for q in p.glob('shape*.json'))>1150: raise SystemExit('budget')
    start=time.process_time()
    retries.clear()
    rng=np.random.default_rng(int(np.random.SeedSequence([20261220,159,4,6,s]).generate_state(1)[0]))
    x=rng.random((rng.poisson(6**4),4))*6
    xf=A.generate(x,A.I,150,None)[0]
    data=dict(seed=s,N=len(x))
    for tag in 'ABC':
        g=[]
        for k in (0,1,-1):
            if tag=='C' and k==0:
                g.append(flat)
                continue
            A.start=time.process_time()
            z=A.geometry(xf if tag=='B' else x,k*.001,150 if tag=='C' else 0)
            np.save(p/f'shape_{s}_{tag}_{k}.npy',z['V'])
            if tag=='B' and not k: flat=z
            g.append(z)
        b,u,v=g
        D=(u['S']-v['S'])/.002
        data[tag]=dict(signed=D[:,0,1].mean(),rms=np.sqrt((D*D).sum((1,2)).mean()),
                       volume_error=max(z['err'] for z in g))
        print(s,tag,data[tag],time.process_time()-start,flush=True)
    data['retries']=retries
    data['cpu']=time.process_time()-start
    (p/f'shape{s}.json').write_text(json.dumps(data,allow_nan=False))
