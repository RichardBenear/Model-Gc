"""GC159-P2a. Flat pullbacks only. Run python src/exgc159p2a.py > record.json."""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import time, json, platform
t0=time.process_time()
import numpy as np, scipy
from scipy.spatial import cKDTree
from scipy.linalg import expm
import exgc137b as B, exgc151 as R

L=4.
rc,eta=R.RC,R.ETA
k=2*np.pi/L
def guard():
    if time.process_time()-t0>300: raise RuntimeError('CPU stop')
def wrap(d): return d-L*np.rint(d/L)
def norm(d): return np.linalg.norm(d,axis=-1)

class Chart:
    def __init__(self,name,e):
        self.name,self.e=name,e
        self.axis={'shift':0,'long':2}.get(name)
        self.A=np.eye(4)
        if name=='clock': self.A=expm(e*np.diag([-3,1,1,1])/np.sqrt(48))
        if name=='shear':
            h=np.zeros((4,4)); h[0,1]=h[1,0]=1
            self.A=expm(np.arcsinh(e)*h/2)
        self.inv=np.linalg.inv(self.A)
    def y(self,x):
        y=x@self.A.T
        if self.axis is not None: y[:,self.axis]+=self.e/k*np.sin(k*x[:,2])
        return y
    def inverse(self,y):
        x=y@self.inv.T
        if self.axis==0: x[:,0]-=self.e/k*np.sin(k*y[:,2])
        if self.axis==2:
            for _ in range(6):
                z=k*x[:,2]
                x[:,2]-=(x[:,2]+self.e/k*np.sin(z)-y[:,2])/(1+self.e*np.cos(z))
        return x
    def jac(self,x):
        J=np.broadcast_to(self.A,(len(x),4,4)).copy()
        if self.axis is not None: J[:,self.axis,2]+=self.e*np.cos(k*x[:,2])
        return J

def flat_forces(y,A):
    # Independent Cartesian reference. For noncubic periods, explicitly tile a halo.
    if np.array_equal(A,np.eye(4)):
        q=y%L
        i,j=cKDTree(q,boxsize=L).query_pairs(rc,output_type='ndarray').T
        d=wrap(q[j]-q[i])
    else:
        x=(y@np.linalg.inv(A).T)%L
        base=x@A.T
        idx=np.arange(len(x)); halo=x.copy()
        for a in range(4):
            take=np.where((halo[:,a]<1.4)|(halo[:,a]>L-1.4))[0]
            z=halo[take].copy()
            z[:,a]+=np.where(z[:,a]<1.4,L,-L)
            halo=np.vstack([halo,z]); idx=np.r_[idx,idx[take]]
        images=halo@A.T
        p=cKDTree(base).sparse_distance_matrix(cKDTree(images),rc,output_type='coo_matrix')
        keep=p.row<idx[p.col]; i,b=p.row[keep],p.col[keep]; j=idx[b]
        d=images[b]-base[i]
    r=norm(d)
    v=4/rc*(1-r/rc)**3
    t=d*(v/r)[:,None]; F=np.zeros_like(y)
    np.add.at(F,i,-t); np.add.at(F,j,t)
    return F,dict(zip((i*len(y)+j).tolist(),r.tolist()))

def step(c,x,mode,observe=False):
    # For these charts the inverse map is Lipschitz with constant <= 1/0.7.
    # Thus all active pairs are within 1.15/0.7 < L/2 in coordinate distance.
    radius=1.25*rc if mode=='old' else rc/0.7
    i,j=cKDTree(x%L,boxsize=L).query_pairs(radius,output_type='ndarray').T
    d=c.y(x[i]+wrap(x[j]-x[i]))-c.y(x[i])
    r=norm(d); keep=r<rc; i,j,d,r=i[keep],j[keep],d[keep],r[keep]
    w=4*(1-r/rc)**3/rc
    f=np.zeros_like(x)
    t=d*(w/np.maximum(r,1e-12))[:,None]
    np.add.at(f,i,-t); np.add.at(f,j,t)
    J=c.jac(x)
    cov=np.einsum('nji,nj->ni',J,f)
    if mode=='old': out=x+eta*cov
    else:
        g=J.transpose(0,2,1)@J
        u=np.linalg.solve(g,cov[...,None])[...,0]
        out=x+eta*u if mode=='raised' else c.inverse(c.y(x)+eta*np.einsum('nij,nj->ni',J,u))
    return out,dict(zip((i*len(x)+j).tolist(),r.tolist())) if observe else None

def measure(c,x,ref,links,mode):
    _,edges=step(c,x,mode,True)
    delta=wrap((c.y(x)-ref)@c.inv.T)@c.A.T
    a=norm(delta)
    return dict(max=float(a.max()),rms=float(np.sqrt(np.mean(a*a))),
                changed=len(links.keys()^edges.keys()),active=len(links),
                distance=max(abs(links[p]-edges[p]) for p in links.keys()&edges.keys()))

def operator(positions):
    # Same physical chart, common spin frame and antiperiodic cycles.
    out={}
    for name,y in positions.items():
        guard()
        C=B.Curved(y%L,B.Metric('flat',L=L,d=4),L)
        M=C.operator(0.3).tocsr()
        if name=='ref': ref=M
        out[name]=dict(relative=float(scipy.sparse.linalg.norm(M-ref)/scipy.sparse.linalg.norm(ref)),
                       incomplete=int(C.incomplete),onesided=int(C.onesided))
    return out

def run():
    rows=[]; spot={}; check={}
    for seed in range(141004000,141004003):
        rng=np.random.default_rng(seed); X=rng.random((rng.poisson(256),4))*L
        for tag,amp in [('flat',0.),('clock',.10),('shear',.001),('shift',.30),('long',.30)]:
            for e in ([amp,-amp] if amp else [0.]):
                c=Chart(tag,e); ref=c.y(X)
                states={m:X.copy() for m in ('old','raised','intrinsic')}
                for n in range(1,151):
                    guard()
                    ref=ref+eta*flat_forces(ref,c.A)[0]
                    states={m:step(c,x,m)[0] for m,x in states.items()}
                    if n not in (1,150): continue
                    links=flat_forces(ref,c.A)[1]
                    rows.append(dict(seed=seed,N=len(X),tag=tag,e=e,n=n,
                                     **{m:measure(c,x,ref,links,m) for m,x in states.items()}))
                    if seed==141004000 and e>0 and (tag=='shear' or (n==1 and tag in ('shift','long'))):
                        met=B.Metric('const',M=c.A.T@c.A) if tag=='shear' else B.Metric('gauge' if tag=='shift' else 'gaugez',eps=e)
                        old=R.relax(X,L,met,K=n)
                        check[tag+str(n)]=float(norm(wrap(old-states['old'])).max())
                    if seed==141004000 and tag=='shift' and e>0 and n==150:
                        spot=operator(dict(ref=ref,**{m:c.y(x) for m,x in states.items()}))
    ok=all(r['intrinsic']['max']<1e-9 and r['intrinsic']['distance']<1e-9 and r['intrinsic']['changed']==0 for r in rows)
    ok &= all(r['old']['max']<1e-9 if r['tag']=='flat' else r['old']['max']>1e-6 for r in rows)
    ok &= spot['intrinsic']['relative']<1e-8 and all(v['incomplete']==0 and v['onesided']==0 for v in spot.values())
    return dict(passed=bool(ok),operator=spot,original_crosscheck=check,rows=rows,
                cpu_s=time.process_time()-t0,python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__)
if __name__=='__main__': print(json.dumps(run(),indent=2))
