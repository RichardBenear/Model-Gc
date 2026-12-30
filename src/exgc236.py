"""EX-GC236. Run python src/exgc236.py from repository root."""
import os
for k in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[k]="1"
import json,time
from pathlib import Path
import numpy as np
from scipy.spatial.distance import pdist,squareform
from scipy.stats import spearmanr
from exgc217 import graph

OUT=Path(__file__).resolve().parents[1]/"results/EX-GC236"
OUT.mkdir(exist_ok=True)

def evolve(L,eps,phase,dt):
    # Strang steps with exact kinetic and onsite subflows
    lam,V=np.linalg.eigh(L.toarray())
    half=(V*np.exp(-.5j*dt*lam))@V.T
    full=half@half
    z=np.exp(1j*phase)
    def conserved(z):
        d=abs(z)**2-1
        return np.array([d.mean(0),((z.conj()*(L@z)).real+eps[:,None]*d+4*d*d).mean(0)])
    initial=conserved(z)
    yield phase,[0.,0.]
    for length in [.35,1.05]:
        z=half@z
        for j in range(round(length/dt)):
            z*=np.exp(-1j*dt*(eps[:,None]+8*(abs(z)**2-1)))
            z=(half if j==round(length/dt)-1 else full)@z
        yield np.angle(z),abs(conserved(z)-initial).max(1).tolist()

def similarities(P):
    R=np.corrcoef(P)
    # Balanced binary variables. p(same) = (1+c)/2
    B=np.where(P>np.median(P,axis=1)[:,None],1.,-1.)
    assert np.all(B.sum(1)==0)
    c=B@B.T/P.shape[1]
    np.fill_diagonal(c,0.)
    I=((1+c)*np.log2(1+c)+(1-c)*np.log2(1-c))/2
    return dict(signed=R,absolute=abs(R),bits=I)

def decode(S):
    A=S.copy()
    np.fill_diagonal(A,-np.inf)
    near=np.argsort(-A,axis=1)[:,:10]
    np.fill_diagonal(A,0)
    return near,spectrum(A)

def spectrum(A):
    C=A-A.mean(0)
    C-=C.mean(1)[:,None]
    w,U=np.linalg.eigh(C)
    w,U=w[::-1],U[:,::-1]
    d=int(np.argmax(-np.diff(w[:9])))+1
    return d,w[:9],U[:,:8]

def score(decoded,X,adj):
    near,(d,w,U)=decoded
    y=pdist(X)
    true=np.argsort(squareform(y),axis=1)[:,1:11]
    def rank(u):
        return float(spearmanr(y,pdist(u)).statistic)
    pred=pdist(U[:,:d])
    scale=pred@y/(pred@pred)
    recall=float((near[:,:,None]==true[:,None,:]).any(2).mean())
    contact=float(adj[np.arange(len(X))[:,None],near].mean())
    rho=rank(U[:,:d])
    return dict(dim=d,eigen=w.tolist(),recall=recall,contacts=contact,rho=rho,
                rho4=rank(U[:,:4]),stress=float(np.linalg.norm(scale*pred-y)/np.linalg.norm(y)),
                hit=bool(d==4 and recall>=.35 and rho>=.65))

def run(n,s):
    L,i,j,eps,_,_,meta=graph(n,s)
    rng=np.random.default_rng(236000+10*n+s)
    P=rng.uniform(-.05,.05,(n,2048))
    order=rng.permutation(n)
    perm=rng.permutation(n)
    # Separate scorer replays GC217 positions, never passed to decode
    X=np.random.default_rng(217000+10*n+s).random((n,4))[order]*n**.25
    adj=(L.toarray()<0)[order][:,order]
    assert adj.sum()==2*len(i)
    d,w,U=spectrum(X@X.T)
    assert d==4 and np.max(abs(pdist(U[:,:d]*np.sqrt(w[:d]))-pdist(X)))<1e-10
    rows={}
    def record(key,phase,drift):
        R=similarities(phase[order])
        rec={name:score(decode(A),X,adj) for name,A in R.items()}
        rec['drift']=drift
        rec['max_angle']=float(np.max(abs(phase)))
        rows[key]=rec
    for t,(phi,drift) in zip(['initial','primary','late'],evolve(L,eps,P,.025)):
        record(t,phi,drift)
        if t=='primary':
            record('half1',phi[:,:1024],drift)
            record('half2',phi[:,1024:],drift)
            record('permuted',phi[perm],drift)
    if s==0 and n==128:
        for t,(phi,drift) in zip(['start','fine','fineLate'],evolve(L,eps,P,.0125)):
            if t!='start': record(t,phi,drift)
    return dict(n=n,seed=s,degree=meta['degree'],rows=rows)

if __name__=='__main__':
    start=time.process_time()
    graphs=[]
    for n in [128,256]:
        for s in range(4):
            g=run(n,s)
            graphs.append(g)
            r=g['rows']['primary']['signed']
            print(n,s,*[round(r[k],3) for k in ['recall','contacts','dim','rho','rho4']],flush=True)
    (OUT/'records.json').write_text(json.dumps(graphs,indent=2,allow_nan=False)+'\n')
    print('CPU seconds',time.process_time()-start)
