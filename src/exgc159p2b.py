"""GC159 P2b. Numerical geodesics for the shift, longitudinal and TT1 metrics of GC141/151."""
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMBA_NUM_THREADS'):
    os.environ[k]='1'
import time,sys,json,platform
start=time.process_time()
import numpy as np, scipy, numba
from numba import njit
from math import sin,cos,sqrt
from scipy.spatial import cKDTree
import exgc159p2a as A
import exgc137b as B

def guard():
    if time.process_time()-start>1300: raise RuntimeError('CPU guard')

# Cyclic coordinates 0,1,3. Integrate x,y,z and z speed by RK4.
# For longitudinal use conserved signed proper speed instead of z speed.
@njit
def rhs(kind,z,v,p,q,e,k):
    h=e*cos(k*z)
    if kind==1: return p-h*v,q,v,0.
    if kind==2: return p,q,v/(1+h),0.
    a=sqrt(1+h*h)
    dh=-e*k*sin(k*z)
    return a*p-h*q,a*q-h*p,v,dh*(p*q-0.5*h/a*(p*p+q*q))

@njit
def shoot(kind,z,u,w,v,e,k,n):
    h=e*cos(k*z)
    p,q=u,w
    if kind==1: p+=h*v
    elif kind==2: v*=1+h
    else:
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
            if kind==2: dz*=(1+e*cos(k*(z+c)))/(1+e*cos(k*z))
            u+=dx
            w+=dy
            v+=dz
        else: raise RuntimeError('unresolved log')
        out[j,0],out[j,1],out[j,2]=u,w,v
    return out

def relax(X,L,met,n=16,old=False,watch=None):
    kind={'const':0,'flat':0,'gauge':1,'gaugez':2,'tt1':3}[met.kind]
    if not met.eps: kind=0
    assert abs(met.eps)<=.30 and L>=4 and (not old or kind==0)
    if met.kind=='const': assert np.linalg.eigvalsh(met.M).min()>.8
    # min length stretch >=0.7 for gauges, >0.8 for TT1 and tested constants.
    rc=A.rc
    radius=rc/(.7 if kind in (1,2) else .8)
    for step in range(1,151):
        guard()
        P=np.array(sorted(cKDTree(X%L,boxsize=L).query_pairs(radius)),dtype=np.int64).reshape(-1,2)
        i,j=np.vstack([P,P[:,::-1]]).T
        d=X[j]-X[i]; d=(X[j]-L*np.round(d/L))-X[i]
        v=flow(kind,X[i],d,met.eps,met.k,n,True) if kind else d
        gv=np.einsum('nab,nb->na',met.g(X[i]),v)
        r=np.sqrt(np.einsum('na,na->n',v,gv))
        w=np.where(r<rc,4*(1-r/rc)**3/rc,0.)
        # v is g^-1(g v), the raised gradient direction.
        F=np.zeros_like(X)
        np.add.at(F,i,-(w/np.maximum(r,1.e-12))[:,None]*(gv if old else v))
        u=A.eta*F
        X=X+(flow(kind,X,u,met.eps,met.k,n,False) if kind else u)
        if watch and step in (1,150): watch(step,X)
    return X%L

def check():
    seed=141004000
    rng=np.random.default_rng(seed)
    X=rng.random((rng.poisson(256),4))*4
    rows=[]; passed=True
    for tag,e in [('clock',.1),('shear',.001),('shift',.3),('long',.3)]:
        c=A.Chart(tag,e); y=c.y(X)
        met=B.Metric({'shift':'gauge','long':'gaugez'}.get(tag,'const'),eps=e,M=c.A.T@c.A)
        refs={}
        for step in range(1,151):
            y=y+A.eta*A.flat_forces(y,c.A)[0]
            if step in (1,150): refs[step]=(y,A.flat_forces(y,c.A)[1])
        errs=[]
        for n in ([16,32] if tag in ('shift','long') else [16]):
            def log(step,x):
                ref,links=refs[step]
                rows.append(dict(tag=tag,n=n,step=step,**A.measure(c,x,ref,links,'intrinsic')))
            relax(X,4,met,n,watch=log)
            errs.append(rows[-1]['max'])
        passed &= all(max(r['max'],r['distance'])<1e-7 and r['changed']==0 for r in rows[-2:])
        if len(errs)>1: passed &= errs[1]<errs[0]
        print(tag,errs,flush=True)
    met=B.Metric('tt1',eps=.001,L=4.)
    a,b=[relax(X,4,met,n) for n in (8,16)]
    diff=float(A.norm(A.wrap(a-b)).max())
    return dict(passed=bool(passed and diff<1e-7),rows=rows,tt1_refinement=diff,seed=seed)

def save(name,data):
    data.update(cpu_s=time.process_time()-start,python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,numba=numba.__version__)
    with open(name+'.json','w') as f: json.dump(data,f,indent=2)
    print(name,data['passed'],data['cpu_s'],flush=True)
if __name__=='__main__': save('numerical_check',check())
