"""P20. Run with src on PYTHONPATH and P16/check.py in its repo location."""
import os, sys, time, json
from pathlib import Path
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[key]='1'
start=time.process_time()
import numpy as np
from scipy.optimize import brentq
if __file__!='<stdin>':
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'P16'))
import check as P

def d(p,W=True):
    return 4*np.sin(p/2)**2*(3/(2+np.cos(p)) if W else 1)
def flat(n,W):
    x,w=np.polynomial.legendre.leggauss(n)
    t=(x+1)/2
    a=d(np.pi*t*t,W)
    def tensor(v,op):
        return op(op(v[:,None,None],v[None,:,None]),v[None,None,:]).ravel()
    S=tensor(a,np.add)
    wt=tensor(w*t,np.multiply)
    def avg(f):return float(wt@f)
    def I(m,v=0.):
        z=(S*np.exp(2*v)+m*m)*np.exp(6*v)
        if W:
            h=np.sqrt(3*z*(z+12))
            f=3*(z+18)/(h*(h+18))
        else:f=1/np.sqrt(z*(z+4))
        return np.exp(6*v)*avg(f)
    def L(m):
        z=S+m*m
        return np.log(2*z+6+np.sqrt(3*z*(z+12)) if W else z+2+np.sqrt(z*(z+4)))
    L0=L(0.)
    gc=1/(16*I(0.))
    def E(m,v=0.,p=0.):
        r=(m*m+np.exp(2*v)*d(p,W))*np.exp(6*v)
        return 2*np.arcsinh(np.sqrt(r/(4-2*r/3 if W else 4)))
    rows=[]
    for scale in [.9,1,1.001,1.01,1.1,1.5,2]:
        g=scale*gc
        def deriv(m,v=0.):return m*(1/g-16*I(m,v))
        def V(m):return m*m/(2*g)-8*avg(L(m)-L0)
        def root(v=0.):return brentq(lambda m:1/g-16*I(m,v),0,10,xtol=1e-14)
        m=root() if scale>1 else 0.
        r=dict(scale=scale,g=g,gap=m,potential=V(m))
        rows.append(r)
        if m==0:continue
        h=1e-5
        H=(deriv(m+h)-deriv(m-h))/(2*h)
        assert H>0 and V(m)<0 and abs(deriv(m))<1e-11
        r.update(H=H)
        if W and m*m>=6:continue
        mass=E(m)
        kin=h*h/(2*(E(m,p=h)-mass))
        Q=(E(root(h),h)-E(root(-h),-h))/(6*h)
        ref=np.sinh(mass)*((6-m*m)**2/36 if W else 1)
        assert abs(kin/ref-1)<1e-4 and abs(Q*ref/m**2-1)<1e-5
        r.update(rest=mass,inertia=kin,clock=Q)
        if scale in [1.001,1.01,1.1]:
            def energy(v=0.,p=0.):
                b=root(v)
                rho=1e-5
                def slope(z):return (E(z+h,v,p)-E(z-h,v,p))/(2*h)
                y=brentq(lambda z:deriv(z,v)+rho*slope(z),.7*b,b)
                # Integrate the change in vacuum potential, avoiding cancellation
                dv=(y-b)*(deriv(b,v)+4*deriv((y+b)/2,v)+deriv(y,v))/6
                return E(y,v,p)+dv/rho,y
            e,y=energy()
            step=.0002
            k=step**2/(2*(energy(p=step)[0]-e))
            q=(energy(step)[0]-energy(-step)[0])/(6*step)
            assert y<m and e<mass
            r.update(loadGap=y,loadEnergy=e,loadInertia=k,loadClock=q,
                     binding=mass-e,leadingBinding=1e-5*(m/ref)**2/(2*H))
    return dict(order=n,Whitney=W,critical=gc,rows=rows)
out=[flat(n,W) for W in [False,True] for n in (24,40,64)]
for i in (2,5):assert abs(out[i]['critical']/out[i-1]['critical']-1)<1e-5

def ripple(n,L,b):
    v=b*np.cos(2*np.pi*np.arange(n)/n)
    solve,_=P.engine(v)
    z=d(2*np.pi*np.arange(n)/n)
    total=np.zeros((2,len(P.m)))
    u=2*np.pi*(np.arange(L//2)+.5)/L
    for i,j,t in np.ndindex((L//2,)*3):
        if i>j:continue
        x=u[[i,j,t]]
        k=x-.9*np.sin(x)
        w=(1+(i!=j))*np.prod(2*(1-.9*np.cos(x))/L)
        p=d(k)
        l=np.exp(2*v[:,None])*(z+p[0]+p[1])+np.exp(-6*v[:,None])*p[2]
        local=-8*np.log(l[:,:,None]+P.m**2).sum(1).mean(0)
        total+=w*(solve(k)-local)
        if time.process_time()-start>300:raise TimeoutError
    return dict(n=n,L=L,b=b,K=(total*4/(n*b*b*(2*np.sin(np.pi/n))**2)).tolist())
P.m=np.array([0]+[r['gap'] for r in out[-1]['rows'][2:5]])
rip=[ripple(n,L,b) for n in [8,16] for L,b in [(12,.01),(20,.01),(20,.005)]]
print(json.dumps(dict(flat=out,ripple=rip,cpu=time.process_time()-start),indent=2))
