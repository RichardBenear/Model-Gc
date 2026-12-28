"""EX-GC217. python src/exgc217.py. NumPy, SciPy. Run from repo root."""
import os
for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
import json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.sparse import csr_matrix,diags
from scipy.sparse.linalg import eigsh
from scipy.optimize import brentq
from scipy.spatial import HalfspaceIntersection,Delaunay,distance

OUT=Path(__file__).resolve().parents[1]/"results/EX-GC217"


def graph(n,s):
    rng=np.random.default_rng(217000+10*n+s)
    side=n**.25
    X=rng.random((n,4))*side
    eps=rng.uniform(-.5,.5,n)
    eps-=eps.mean()
    phase=rng.uniform(-.05,.05,n)
    # Delaunay neighbors suffice to clip each site's Voronoi cell.
    ptr,idx=Delaunay(X).vertex_neighbor_vertices
    walls=np.column_stack([np.vstack([np.eye(4),-np.eye(4)]),np.r_[-side*np.ones(4),np.zeros(4)]])
    sq=(X*X).sum(1)
    adj=np.zeros((n,n))
    for i,p in enumerate(X):
        js=idx[ptr[i]:ptr[i+1]]
        cuts=np.column_stack([2*(X[js]-p),sq[i]-sq[js]])
        h=HalfspaceIntersection(np.vstack([cuts,walls]),p)
        active=np.array(h.dual_vertices)
        adj[i,js[active[active<len(js)]]]=1
    assert np.array_equal(adj,adj.T)
    i,j=np.where(np.triu(adj))
    deg=adj.sum(1)
    L=(diags(deg)-csr_matrix(adj))/deg.mean()
    gap=float(np.sort(eigsh(L,k=2,which="SM",return_eigenvectors=False,
                             tol=1e-11,v0=np.arange(n,dtype=float)+1))[1])
    def energy(x):
        return np.mean(1-np.cos(x*(phase[i]-phase[j])))
    factor=brentq(lambda x:energy(x)-.00082,0,5)
    z=np.exp(1j*factor*phase)
    H=float(energy(factor))
    budget=H+np.mean(eps**2)/16
    # RMS edge difference of z <= sqrt(2*budget).
    # ||u-z|| <= ||rho-1||, then use maximum degree to bound its edge RMS.
    radius=np.sqrt(budget/4)+np.sqrt(np.mean(eps**2))/8
    edge_bound=1-.5*(np.sqrt(2*budget)+np.sqrt(4*deg.max()/deg.mean())*radius)**2
    meta=dict(n=n,s=s,edges=len(i),gap=gap,degree=float(deg.mean()),max_degree=int(max(deg)),
              phase_factor=factor,H=H,budget=float(budget),bound=float(np.sqrt(max(0,1-budget/gap))),
              no_slip=bool(n*budget<gap),edge_bound=float(edge_bound))
    dist=distance.cdist(X,X)
    shells=[]
    for label,mask in (("local",(dist>=.75)&(dist<=1.25)),("far",dist>=side)):
        count=int(mask.sum())
        assert count
        meta[label+"_pairs"]=count//2
        shells.append(csr_matrix(mask,dtype=float)/count)
    return L,i,j,eps,z,shells,meta


def run(args,g,dt,end):
    L,i,j,eps,z0,shells,meta=args
    n=len(z0)
    # Degree 8 Taylor via Horner. Merge neighboring linear half steps between samples.
    A=L.astype(complex)*(-1j*dt)
    def advance(z,half=False):
        v=z
        h=.5 if half else 1.
        for k in range(8,0,-1):
            v=z+(h/k)*(A@v)
        return v
    steps=round(.5/dt)
    records=[]
    z=z0.copy()
    for t in range(2*end+1):
        if t:
            z=advance(z,True)
            for h in range(steps):
                z*=np.exp(-1j*dt*(eps+g*(np.abs(z)**2-1)))
                z=advance(z,h==steps-1)
        if t==4:
            early=np.stack([z.real,z.imag],axis=1).tolist()
        rho=abs(z)**2-1
        energy=(np.vdot(z,L@z).real+eps@rho+g*.5*(rho@rho))/n
        u=z/abs(z)
        edge=(u[i].conj()*u[j]).real
        local,far=[float(u.real@(M@u.real)+u.imag@(M@u.imag)) for M in shells]
        records.append([abs(z.mean()),abs(u.mean()),edge.mean(),local,far,
                        np.mean(edge<.95),edge.min(),abs(energy-meta["H"]),abs(rho.mean())])
    a=np.array(records)
    keys="R phase edge local far weak_fraction worst_edge energy norm".split()
    def stats(arr):
        return {k:dict(mean=float(x.mean()),sd=float(x.std()),minimum=float(x.min()),maximum=float(x.max()))
                for k,x in zip(keys,arr.T)}
    return dict(g=g,dt=dt,early=early,late=stats(a[200:401]),all=stats(a),
                extension=stats(a[600:]) if end==400 else None,
                trace_10=a[::20,:5].tolist())


def job(ns):
    n,s=ns
    args=graph(n,s)
    row=dict(graph=args[-1],main=run(args,8,.02,400 if s==0 else 200),
             linear=run(args,0,.02,200))
    if s==0:
        row["half"]=run(args,8,.01,200)
    path=OUT/f"n{n}_s{s}.json"
    path.write_text(json.dumps(row,indent=1)+"\n")
    return n,s,row["graph"]["gap"],row["main"]["late"]["R"]["mean"]


if __name__=="__main__":
    OUT.mkdir(exist_ok=True)
    with ProcessPoolExecutor(4) as pool:
        for result in pool.map(job,[(n,s) for n in (32,128,512,2048) for s in range(4)]):
            print(result,flush=True)
