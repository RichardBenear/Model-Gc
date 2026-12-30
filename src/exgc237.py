"""Run python src/exgc237.py from repo root. NumPy and SciPy."""
from exgc236_controls import geometry, normalized
from exgc236 import np, time, json, decode, evolve, Path
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr
from scipy.sparse.csgraph import shortest_path
OUT=Path(__file__).resolve().parents[1]/"results/EX-GC237"
OUT.mkdir(exist_ok=True)
N=256

def rank(a,b):
    return float(spearmanr(a.ravel(),b.ravel()).statistic)

def rms(a):
    return float(np.mean(a*a)**.5)

def infer(phi):
    near,_=decode(np.corrcoef(phi))
    A=np.zeros((N,N))
    A[np.arange(N)[:,None],near]=1
    A=np.maximum(A,A.T)
    _,_,U=normalized(A)
    D=cdist(U[:,:4],U[:,:4])
    return D/rms(D[np.triu_indices(N,1)]),A

def quantile(P,dt,q):
    mass=dt*(P[1:]+P[:-1])/2
    acc=mass.cumsum(0)
    target=q*acc[-1]
    k=(acc<target).sum(0)
    v=np.arange(len(k))
    return dt*(k+1-(acc[k,v]-target)/mass[k,v]),acc[-1]

def probe(L,eps,kick,emit,pairs,dt=.025,h=.0001,background=None):
    # 12 positive, 12 negative and a single source-only background.
    phase=np.zeros((N,25))+kick[:,None]
    phase[emit,np.arange(12)]+=h
    phase[emit,12+np.arange(12)]-=h
    z=np.exp(1j*phase)
    if background is not None:
        z*=background[:,None]
    lam,V=np.linalg.eigh(L.toarray())
    H=(V*np.exp(-.5j*dt*lam))@V.T
    def energy(z):
        r=abs(z)**2-1
        return (z.conj()*(L@z)).real.sum(0)+eps@r+4*(r*r).sum(0)
    e0=energy(z)
    power=[]
    err=np.zeros(2)
    loc=[]
    for k in range(round(1.5/dt)+1):
        if k:
            z=H@z
            z*=np.exp(-1j*dt*(eps[:,None]+8*(abs(z)**2-1)))
            z=H@z
        response=(z[:,:12]-z[:,12:24])/(2*h)
        power.append(abs(response.T[pairs])**2)
        err=np.maximum(err,[abs((abs(z)**2).sum(0)-N).max(),abs(energy(z)-e0).max()])
        if k in (0,round(.35/dt),round(1.5/dt)):
            x=z[:,-1]
            r=abs(x)**2-1
            # Each edge's energy is shared equally by its endpoints.
            local=(x.conj()*(L@x)).real-.5*(L@(abs(x)**2))+eps*r+4*r*r
            assert abs(local.sum()-energy(z)[-1])<1e-9
            loc.append(local)
    P=np.array(power)
    t50,E=quantile(P,dt,.5)
    t20,_=quantile(P,dt,.2)
    return np.array([t50,t20,E]),np.array(loc),err

def run(seed):
    rng=np.random.default_rng(237000+seed)
    X,L,eps=geometry(N,seed,4)
    adj=L.toarray()<0
    a=int(np.linalg.norm(X-2,axis=1).argmin())
    b=next(int(i) for i in np.linalg.norm(X-1,axis=1).argsort() if i!=a)
    elig=np.setdiff1d(np.arange(N),[a,b])
    emit=rng.choice(elig,12,replace=False)
    pairs=np.where((emit[:,None]!=np.arange(N))&np.isin(np.arange(N),elig))
    ij=emit[pairs[0]],pairs[1]
    tri=np.triu_indices(N,1)
    kicks=np.zeros((3,N))
    kicks[1,a]=kicks[2,b]=1
    maps=[]; graphs=[]; drift=[]
    for rep in range(2):
        jitter=rng.uniform(-.05,.05,(N,2048))
        for kick in kicks:
            gen=evolve(L,eps,jitter+kick[:,None],.025)
            next(gen)
            phi,err=next(gen)
            assert abs(phi).max()<3
            D,A=infer(phi)
            maps.append(D)
            graphs.append(A)
            drift.append(err)
    M=np.array(maps).reshape(2,3,N,N)
    G=np.array(graphs).reshape(2,3,N,N)
    dist=M[:,:,ij[0],ij[1]]
    changes=dist[:,1:]-dist[:,:1]
    def measure(*args):
        return tuple(map(np.array,zip(*(probe(L,eps,k,emit,pairs,*args) for k in kicks))))
    T,loc,err=measure()
    delta=T[1:]-T[:1]
    hop=shortest_path(adj,directed=False,unweighted=True)[ij]
    truth=cdist(X,X)
    r=dict(seed=seed,sites=[a,b],emitters=emit.tolist(),pairs=len(hop),
           baseline=[rank(u,T[0,0]) for u in (truth[ij],hop,*dist[:,0])],
           medianTime=float(np.median(T[0,0])),error=err.max(0).tolist(),
           mapDrift=np.max(drift,0).tolist(),noise=rms((M[0,0]-M[1,0])[tri]),
           truthRank=[rank(m[tri],truth[tri]) for m in maps],sources=[])
    if seed==0:
        r['checks']=[]
        for args in [(.0125,.0001),(.025,.00005)]:
            alt,_,er=measure(*args)
            y=(alt[1:]-alt[:1])[:,0]
            r['checks'].append(dict(args=args,err=er.max(0).tolist(),rank=rank(y,delta[:,0]),
                                    relative=rms(y-delta[:,0])/rms(delta[:,0])))
    for k,h in enumerate([a,b]):
        d=delta[k]
        near=adj[h,ij[0]]|adj[h,ij[1]]
        local=loc[k+1]-loc[0]
        frac=(local[:,adj[h]|(np.arange(N)==h)].sum(1)/local.sum(1))
        row=dict(energy=local.sum(1).tolist(),localShare=frac.tolist(),nearCount=int(near.sum()),
                 timeRMS=rms(d[0]),nearRMS=rms(d[0,near]),remoteRMS=rms(d[0,~near]),
                 responseRMS=rms(d[2])/rms(T[0,2]),repeat=rank(*changes[:,k]),maps=[])
        for rep in range(2):
            x=changes[rep,k]
            diff=M[rep,k+1]-M[rep,0]
            edges=G[rep,k+1]+G[rep,0]
            row['maps'].append(dict(lengthRMS=rms(diff[tri]),
                turnover=float((edges==1).sum()/(edges>0).sum()),rho=rank(x,d[0]),
                wrong=rank(changes[rep,1-k],d[0]),early=rank(x,d[1]),
                near=rank(x[near],d[0,near]),remote=rank(x[~near],d[0,~near])))
        r['sources'].append(row)
    np.savez_compressed(OUT/f'seed{seed}.npz',length=dist,probe=T,local=loc,
                        endpoints=np.array(ij),hops=hop,sourceAdj=adj[[a,b]],edges=G.astype(bool))
    return r

if __name__=='__main__':
    start=time.process_time()
    rows=[]
    for seed in range(8):
        r=run(seed)
        rows.append(r)
        print(seed,r['sites'],[(round(x['repeat'],2),round(x['maps'][0]['rho'],3)) for x in r['sources']],flush=True)
    (OUT/'scores.json').write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
    print('CPU seconds',time.process_time()-start)
