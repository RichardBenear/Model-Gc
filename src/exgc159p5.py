"""EX-GC159 P5. Run python path/to/src/exgc159p5.py run in an empty directory.
The driver uses the P2d supervisor, P2b TT1 geodesic equations and GC147 geometry.
"""
import os,sys,json,time,platform
from pathlib import Path
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMBA_NUM_THREADS'):
    os.environ[k]='1'
jobs=[(5,0),(5,1),(4,0),(4,1),(4,6),(4,7),(4,2),(4,3),(5,2)]
# 6 and 7 repeat selected seed-zero configurations at half strain and double resolution.
def run():
    import psutil,subprocess
    root=Path(__file__).resolve()
    assert not Path('p5_ledger.json').exists()
    queue=jobs.copy(); active={}; finished=[]; total=0.
    while queue or active:
        used=total+sum(t for _,t in active.values())
        while queue and len(active)<4 and used<6550:
            if queue==[(5,2)] and used>4850:
                queue.clear()
                break
            l,i=queue.pop(0)
            p=subprocess.Popen([sys.executable,'-u',str(root),str(l),str(i)])
            active[p]=((l,i),0.)
        if not active: break
        time.sleep(2)
        for p,(j,t) in list(active.items()):
            try:
                a=psutil.Process(p.pid).cpu_times()
                t=max(t,a.user+a.system)
            except psutil.NoSuchProcess: pass
            active[p]=(j,t)
            if p.poll() is not None:
                f=Path('L%d_s%d.json'%j)
                t=max(t,json.loads(f.read_text())['cpu_s'] if f.exists() else 0.)+3
                finished.append(dict(job=j,exit=p.returncode,upper_s=t))
                total+=t
                del active[p]
        used=total+sum(t for _,t in active.values())
        if used>=6820:
            for p in active: p.terminate()
            for p in active: p.wait()
            print('CPU stop',used,flush=True)
        Path('p5_ledger.json').write_text(json.dumps(dict(finished=finished,remaining=queue,active=list(active.values()),charged_s=used),indent=1))
        if used>=6820: break


if __name__=='__main__' and sys.argv[1]=='run':
    run()
    sys.exit(0)
start=time.process_time()
import numpy as np, scipy, numba
from numba import njit
from math import sin,cos,sqrt,fsum
from scipy.spatial import cKDTree
import exgc137 as A, exgc137b as B, exgc139 as N, exgc147 as F, exgc151 as R

PV=[(.3,1.),(.6,-2.),(.9,9/7),(1.2,-2/7)]
class Slabs(B.Metric):
    def __init__(self,L,e):
        super().__init__('tt1',L=L,d=4)
        self.coef=e
    def g(self,X):
        z=np.atleast_2d(X)[:,2]
        u,a,b,x,y=self.coef
        def band(t):
            p=(z-t+.75)%self.L
            q=np.pi*p/1.5
            return np.where(p<1.5,32*np.sin(q)**6/(30-3*np.cos(6*q)),0.)
        h=u+a*band(x)+b*band(y)
        M=np.broadcast_to(np.eye(4),(len(z),4,4)).copy()
        M[:,0,1]=M[:,1,0]=h
        M[:,0,0]=M[:,1,1]=np.sqrt(1+h*h)
        return M

@njit
def profile(e,k,z):
    h=e[0]; d=0.
    for j in (1,2):
        if e[j]==0.: continue
        w=(z-e[j+2]+.75)%(2*np.pi/k)
        if w>=1.5: continue
        t=np.pi*w/1.5
        a=sin(t); x=a*a
        den=27+x*(54+x*(-144+96*x))
        h+=e[j]*32*x**3/den
        d+=e[j]*32*x*x*(3*den-x*(54-288*x+288*x*x))/den**2*(2*np.pi/1.5)*a*cos(t)
    return h,d

@njit
def rhs(kind,z,v,p,q,e,k):
    h,dh=profile(e,k,z)
    a=sqrt(1+h*h)
    return a*p-h*q,a*q-h*p,v,dh*(p*q-0.5*h/a*(p*p+q*q))

@njit
def shoot(kind,z,u,w,v,e,k,n):
    h,_=profile(e,k,z)
    a=sqrt(1+h*h)
    p,q=a*u+h*w,h*u+a*w
    x=y=0.
    z0=z
    dt=1./n
    for j in range(n):
        a,b,c,d=rhs(kind,z,v,p,q,e,k)
        f,g,h1,i=rhs(kind,z+c*dt/2,v+d*dt/2,p,q,e,k)
        l,m,o,r=rhs(kind,z+h1*dt/2,v+i*dt/2,p,q,e,k)
        s,t,u1,w1=rhs(kind,z+o*dt,v+r*dt,p,q,e,k)
        x+=dt*(a+2*f+2*l+s)/6
        y+=dt*(b+2*g+2*m+t)/6
        z+=dt*(c+2*h1+2*o+u1)/6
        v+=dt*(d+2*i+2*r+w1)/6
    return x,y,z-z0

@njit
def flow(kind,X,D,e,k,n,inverse):
    out=D.copy()
    for j in range(len(X)):
        z=X[j,2]
        u,w,v=D[j,0],D[j,1],D[j,2]
        for it in range(12):
            a,b,c=shoot(kind,z,u,w,v,e,k,n)
            if not inverse:
                u,w,v=a,b,c
                break
            dx,dy,dz=D[j,0]-a,D[j,1]-b,D[j,2]-c
            if max(abs(dx),abs(dy),abs(dz))<2.e-13: break
            u+=dx
            w+=dy
            v+=dz
        else: raise RuntimeError('unresolved log')
        out[j,0],out[j,1],out[j,2]=u,w,v
    return out


def move(X,D,m,n,inverse):
    if m.coef[1]==m.coef[2]==0: return D
    return flow(3,X,D,m.coef,m.k,n,inverse)

def relax(X,L,m,n):
    for it in range(150):
        # length stretch >= exp(-asinh(.002)/2) > .998
        pairs=cKDTree(X%L,boxsize=L).query_pairs(R.RC/.998,output_type='ndarray')
        i,j=np.vstack([pairs,pairs[:,::-1]]).T
        d=X[j]-X[i]; d-=L*np.rint(d/L)
        v=move(X[i],d,m,n,True)
        r=np.sqrt(np.einsum('ni,nij,nj->n',v,m.g(X[i]),v))
        w=4/R.RC*np.maximum(1-r/R.RC,0)**3
        f=np.zeros_like(X); np.add.at(f,i,-(w/r)[:,None]*v)
        X=X+move(X,R.ETA*f,m,n,False)
    return X%L

def verify(L,X):
    m=Slabs(L,(.001,.001,-.001,0.,2.))
    gt=N.GammaTable(m,L)
    a=X[:64]; rng=np.random.default_rng(1504)
    d=rng.normal(size=a.shape); d*=1.14/np.linalg.norm(d,axis=1)[:,None]
    v=move(a,d,m,32,True)
    w,_,ok=N.logmap(gt,a,a+d,96)
    y=N.integrate(gt,a,v,96)[0]
    err=lambda z: float(np.linalg.norm(z,axis=1).max())
    check=dict(tangent=err(w-v),endpoint=err(y-a-d),all_ok=bool(ok.all()))
    print('verification',check,flush=True)
    assert ok.all() and max(check['tangent'],check['endpoint'])<1e-7
    return check

def worker(L,job):
    s=job if job<6 else 0
    h=.0005 if job==6 else .001
    n=16 if job==7 else 8
    rng=np.random.default_rng(int(np.random.SeedSequence([20261220,159,4,L,s]).generate_state(1)[0]))
    X=rng.random((rng.poisson(L**4),4))*L
    out=dict(L=L,seed=s,job=job,N=len(X),h=h,n=n,PV=PV,check=verify(L,X),cases={},
             python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,numba=numba.__version__)
    zero=Slabs(L,(0.,0.,0.,0.,0.))
    Xf=relax(X,L,zero,n)
    def logmap(G,a,b,ns):
        return move(a,b-a,met,ns,True),0.,np.ones(len(a),bool)
    # Worker-local replacement only. GC139 parallel transport is unchanged.
    met=zero
    N.logmap=logmap
    cb=F.Combi(Xf,zero,L,ns=2*n)
    assert cb.incomplete==0
    keys={'flat':(0,0,0,0.,0.)}
    for a in (-1,1): keys[f'u{a}']=(a,0,0,0.,0.)
    for i in ([0,4] if job>=6 else range(2*L)):
        for a in (-1,1):
            keys[f'b{i}_{a}']=(0,a,0,i/2,0.)
            for b in (-1,1):
                keys[f'm{i}_{a}_{b}']=(a,b,0,i/2,0.)
    for i in range(4,L+1):
        for a in (-1,1):
            for b in (-1,1):
                keys[f'gap{i}_{a}_{b}']=(0,a,b,0.,i/2)
    for idx,(key,(u,a,b,x,y)) in enumerate(keys.items()):
        met=Slabs(L,(h*u,h*a,h*b,x,y))
        pts=Xf if key=='flat' else R.aligned(relax(X,L,met,n),Xf,L)
        g=F.Geo(cb,pts,met,risky=np.zeros(len(X),bool) if key=='flat' else None)
        assert not g.incomplete and g.V.min()>0
        vals=[A.logdet_dense(g.operator(m)) for m,_ in PV]
        vol=float(g.V.sum())
        if a or b:
            g.V*=L**4/vol
            scaled=[A.logdet_dense(g.operator(m)) for m,_ in PV]
        else: scaled=vals
        assert np.isfinite(vals+scaled).all()
        out['cases'][key]=dict(log=vals,scaled=scaled,risky=int(g.nrisky),one=int(g.onesided),volume=vol)
        out['cpu_s']=time.process_time()-start
        path=Path('L%d_s%d.json'%(L,job))
        path.with_suffix('.tmp').write_text(json.dumps(out,indent=1))
        path.with_suffix('.tmp').replace(path)
        if idx%12==0 or idx+1==len(keys): print(L,job,idx+1,len(keys),round(out['cpu_s'],1),flush=True)
if __name__=='__main__': worker(int(sys.argv[1]),int(sys.argv[2]))
