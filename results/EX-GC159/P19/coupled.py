"""P19 static mean field. python coupled.py [path to P17 results.json]"""
import os
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[key]='1'
import sys,json,time
from pathlib import Path
import numpy as np
from scipy.linalg import eigh,solve
from scipy.optimize import minimize
start=time.process_time()
path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'P17'/'results.json'
def calc(phi,A,B,y,lam,offset=0.):
    n=len(A);I=np.eye(n);R=np.roll(I,-1,axis=0);Delta=R-I
    t=np.exp(-A/2);s=np.exp(-(B+np.roll(B,-1))/4)
    W=Delta.T@(s[:,None]*Delta)/2
    D=(s[:,None]*R-R.T*s[None,:])/2
    L=W+np.diag(y*phi+t)
    scale=np.sqrt(t[:,None]*t[None,:])
    l=L/scale;d=D/scale
    inv=solve(l,I,assume_a='pos')
    T=np.block([[l-d@inv@d,d@inv],[-inv@d,inv]])
    ev,f=eigh(T,subset_by_index=[n,n])
    z=ev[0];E=np.log(z)
    u,v=np.split(f[:,0],2)
    x=u/np.sqrt(t);w=z*v/np.sqrt(t)
    pole=max(np.max(abs(L@x+D@w-z*t*x)),np.max(abs(D@x+L@w-t*w/z)))
    norm=np.sum(t*(z*x*x+w*w/z))
    dphi=Delta@phi
    V=.5*np.sum((s*dphi)**2)+.25*lam*np.sum((phi**2-1)**2)+n*offset
    grad=Delta.T@(s**2*dphi)+lam*phi*(phi**2-1)+y*(x*x-w*w)/norm
    FA=.5*t*((z-1)*x**2+(1-1/z)*w**2)/norm
    link=s*(.5*((Delta@x)**2-(Delta@w)**2)+x*np.roll(w,-1)-w*np.roll(x,-1))/norm
    b=-.25*(link+(s*dphi)**2)
    FB=b+np.roll(b,1)
    return E+V,grad,FA,FB,E,pole
def run(row,y,lam):
    A,B=np.split(np.array(row['x']),2);n=len(A);one=np.ones(n)
    C=np.cos(2*np.pi*np.arange(n)/n)
    def solvefield(seed):
        opt=minimize(lambda p:calc(p,A,B,y,lam)[:2],seed,jac=True,method='L-BFGS-B',
            bounds=[(.01,2.)]*n,options=dict(gtol=1e-10,ftol=1e-15,maxiter=200))
        return opt.x
    init=calc(one,A,B,y,lam)
    p=solvefield(one)
    p2=solvefield(one-.1*(1+C)/2)
    F,g,a,b,E,pr=calc(p,A,B,y,lam)
    off=calc(p,A,B,y,lam,3.25)
    err=max(abs(off[0]-F-3.25*n),np.max(abs(off[1]-g)))
    fd=0;h=1e-5
    for j in range(3):
        for direction in [one,C,np.sin(np.arange(n)*1.7)]:
            args=[p,A,B]; q=[]
            for sign in [1,-1]:
                tmp=args.copy();tmp[j]=args[j]+sign*h*direction
                q.append(calc(*tmp,y,lam)[0])
            fd=max(fd,abs((q[0]-q[1])/(2*h)-[g,a,b][j]@direction))
    assert max(pr,max(abs(g)),fd,err)<1e-7 and .01<p.min()<=p.max()<2 and F<=init[0]+1e-10
    harmonic=2*a@C/n
    return dict(amp=row['a'],y=y,lam=lam,phiMin=p.min(),phiMax=p.max(),minLayer=int(p.argmin()),
        frozenGap=init[4],gap=E,fieldCost=F-E,total=F,lowering=init[0]-F,
        frozenLoad=2*init[2].sum(),load=2*a.sum(),harmonic=harmonic,minA=a.min(),
        meanA=a.mean(),meanB=b.mean(),gradient=max(abs(g)),pole=pr,offsetError=err,fd=fd,
        startDiff=max(abs(p2-p)),phi=p.tolist(),FA=a.tolist(),FB=b.tolist())
rows=[r for r in json.loads(path.read_text())['actual'] if r.get('good')]
out=[]
for r in rows:
    for y in [.1,.3]:
        for lam in [.5,2.]:
            out.append(run(r,y,lam))
            if time.process_time()-start>300:raise SystemExit('cap')
for m in [.001,.01,.1,.3,1.]:
    u=np.ones(16)
    _,_,a,_,E,pr=calc(u,0*u,0*u,m,1.)
    assert max(abs(E-np.log1p(m)),abs(2*a.sum()-m/(1+m)),pr)<1e-10
print(json.dumps(dict(cpu=time.process_time()-start,runs=out),default=float))