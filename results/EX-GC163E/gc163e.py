"""GC163E. Run from results/EX-GC163E. SRC may point to a separate Model-Gc src directory."""
import os,sys,itertools,time,json,platform
from pathlib import Path
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np,scipy
from scipy.spatial import ConvexHull
from functools import lru_cache
sys.path.insert(0,os.getenv('SRC','../../src'))
from exgc159p2c_torus import response as wind
Z={4:[1,122,159,240],2:[1,2,4,7]}
scales=[1.,.5,.25,.125,.0625]
mass=np.array([.3,.6,.9,1.2])
weight=np.array([1.,-2.,9/7,-2/7])
start=time.process_time()

def stretch(e):
    a=np.arcsinh(e)/2
    A=np.eye(4)
    A[0,0]=A[1,1]=np.cosh(a)
    A[0,1]=A[1,0]=np.sinh(a)
    return A

@lru_cache(None)
def cell(P,e):
    # Every site is equivalent. Use exact integer displacements in units P^-3.
    N=P**4
    vec=np.outer(np.arange(N),Z[P])
    t=np.array(list(itertools.product(range(-2,3),repeat=4)))
    q=(((vec+N//2)%N-N//2)[:,None]+N*t).reshape(-1,4)
    q=q[((q*q).sum(1)>0)&((q*q).sum(1)<=(3*P**3)**2)]
    r=q@stretch(e).T/P**3
    hull=ConvexHull(2*r/(r*r).sum(1)[:,None])
    assert hull.equations[:,4].max()<0
    v=-hull.equations[:,:4]/hull.equations[:,4:]
    radius=np.linalg.norm(v,axis=1).max()
    assert 2*radius<3*np.exp(-abs(np.arcsinh(e))/2)
    rows={}
    for i in hull.vertices:
        # Circumcentres on the bisector are vertices of the dual facet.
        y=v[(hull.simplices==i).any(1)]
        normal=r[i]/np.linalg.norm(r[i])
        basis=np.linalg.svd(normal[None],full_matrices=True)[2][1:].T
        area=ConvexHull(y@basis).volume
        rows[tuple(q[i])]=np.r_[area,area*normal]
    keys=sorted(k for k in rows if k>tuple(-np.array(k)))
    assert len(keys)*2==len(rows)==30
    for k in keys:
        assert np.max(abs(rows[k]*[1,-1,-1,-1,-1]-rows[tuple(-np.array(k))]))<1e-10
    block=np.array([rows[k] for k in keys])
    volume=block[:,0]@np.linalg.norm(np.array(keys)@stretch(e).T/P**3,axis=1)/4
    assert abs(volume-1)<1e-9
    return np.array(keys),block,float(volume)

def stencil(P,h):
    raw=[cell(P,j*h) for j in (-2,-1,0,1,2)]
    assert all(np.array_equal(keys,raw[2][0]) for keys,_,_ in raw)
    a,b,c,d,e=[r[1] for r in raw]
    return np.stack([c,(a-8*b+8*d-e)/(12*h),(-a+16*b-30*c+16*d-e)/(12*h*h)])

def modes(P,L):
    # Character on r=j*z/P^3+P*t: exp(i(theta.t+j*(theta.z+2*pi*l)/P^4)).
    assert L%P==0
    N=P**4
    n=L//P
    vec=cell(P,0.)[0]
    j=vec[:,0]%N
    assert np.all((vec-j[:,None]*Z[P])%N==0)
    den=n*N
    angles=np.pi*np.arange(2*den)/den
    co=1-np.cos(angles)
    si=np.sin(angles)
    # theta indices 1,3,...,2n-1. Invert by theta -> 2pi-theta.
    # For simplicity enumerate every mode. Build base-N indices in blocks.
    for first in range(0,L**4,16384):
        idx=np.arange(first,min(first+16384,L**4))
        ell=idx%N
        u=idx//N
        v=np.stack([2*((u//n**d)%n)+1 for d in range(4)],axis=1)
        k=(v@vec.T+(2*n*ell[:,None])*j)% (2*den)
        yield co[k],si[k]

def derivatives(P,L,h=.002,sc=scales):
    st=stencil(P,h)
    W=st[:,:,0].T.copy()
    B=st[:,:,1:].transpose(1,0,2).reshape(len(W),12).copy()
    sums=np.zeros((len(sc),2,4))
    for co,si in modes(P,L):
        w,u,v=(co@W).T
        b,c,d=(si@B).reshape(-1,3,4).transpose(1,0,2)
        z=(b*b).sum(1)
        zp=2*(b*c).sum(1)
        zpp=2*(c*c+b*d).sum(1)
        for i,s in enumerate(sc):
            for a,sign in enumerate((1,-1)):
                for k,m in enumerate(mass):
                    x=w+sign*m*s
                    f=z+x*x
                    sums[i,a,k]+=np.sum(2*((zpp+2*(u*u+x*v))/f-((zp+2*x*u)/f)**2))
    return sums

def direct(P,L,h):
    blocks=[cell(P,e)[1] for e in (0,h,-h)]
    tot=np.zeros(3)
    for co,si in modes(P,L):
        for i,a in enumerate(blocks):
            w=co@a[:,0]
            z=((si@a[:,1:])**2).sum(1)
            for m,c in zip(mass,weight):
                tot[i]+=c*np.sum(np.log(z+(w+m)**2)+np.log(z+(w-m)**2))
    return float(((tot[1]-tot[0])+(tot[2]-tot[0]))/h**2)

def bloch6(h):
    # Independent 16-site motif using the archived full Delaunay engine.
    import exgc147 as F, exgc147_dev4 as D4
    from exgc159p2b_pilot import straight
    F.N.logmap=straight
    x=(np.outer(np.arange(16),Z[2])%16)/8
    totals=[]
    for e in (0,h,-h):
        met=D4.uniform(e)
        cb=F.Combi(x,met,2)
        g=F.Geo(cb,x,met)
        assert not cb.incomplete and not g.incomplete and not g.onesided
        logs=[]
        for j in itertools.product(range(3),repeat=4):
            theta=np.pi*(2*np.array(j)+1)/3
            g.sgn=np.exp(1j*(g.off@theta))
            a=g.operator(0.).toarray()
            K=a[None,:,:]+np.r_[mass,-mass][:,None,None]*np.diag(np.repeat(g.V,4))
            logs.append(np.linalg.slogdet(K)[1])
        totals.append(np.sum(logs,axis=0))
    diff=((totals[1]-totals[0])+(totals[2]-totals[0]))/h**2
    return float(diff.reshape(2,4).mean(0)@weight)

def momentum(L,n):
    # Independent antiperiodic continuum sum. Use polynomial cancellation before summing.
    f=np.bincount((2*np.arange(n)+1)**2).astype(float)
    g=f*np.arange(len(f))
    a=np.convolve(f,f)
    b=np.convolve(g,g)
    i=np.flatnonzero(a)
    c=(np.pi/L)**2
    x=c*i
    tot=0
    for j in range(0,len(x),80):
        ii=i[j:j+80]
        y=x[j:j+80,None]+x
        den=[y+m*m for m in mass]
        R=.27*.72*1.35/np.prod(den,axis=0)
        tot+=np.sum(R*(c*ii[:,None]*a[ii,None]-4*c*c*b[ii,None]*sum(1/d for d in den))*a[i])
    return 32*tot

@lru_cache(None)
def continuum(ls):
    # Dimensionless physical length L*s. Richardson for light tori (1/n^2 tails).
    if ls>=4:
        return wind(ls,32)['total']
    a,b,c=[momentum(ls,n) for n in (12,24,48)]
    return float((64*c-20*b+a)/45)

def even(arr): return arr.mean(axis=0)@weight

def run():
    r=dict(numpy=np.__version__,scipy=scipy.__version__,python=platform.python_version(),checks={},rows=[])
    check=r['checks']
    check['GC155']=direct(4,8,.01)
    check['bloch6']=bloch6(.001)
    check['direct6']=direct(2,6,.001)
    check['continuum']={str(l):[wind(l,20)['total'],continuum(l)] for l in (4,6,8)}
    check['light_continuum']={str(l):[continuum(l),wind(l,64)['total']] for l in (1.5,2.,3.)}
    for P in (4,2):
        for L in ([4,8,12,16,24,32,64] if P==4 else [4,6,8,12,16,24,32,64]):
            if time.process_time()-start>1200: raise RuntimeError('budget')
            raw=derivatives(P,L)
            for s,arr in zip(scales,raw):
                U=even(arr)
                ref=continuum(s*L)
                r['rows'].append(dict(P=P,L=L,s=s,flavours=arr.tolist(),U=U,reference=ref,
                                      excess=U-ref,density=(U-ref)/L**4))
            if L==4:
                check[f'fd{P}']=[even(raw[0]),direct(P,L,.001),direct(P,L,.0005)]
            if L in (4,64):
                idx=0 if L==4 else -1
                alt=even(derivatives(P,L,.004,[scales[idx]])[0])
                check[f'stencil{P}_{L}']=[even(raw[idx]),alt]
            print(P,L,even(raw[0]),even(raw[-1]),round(time.process_time()-start,2),flush=True)
            r['cpu']=time.process_time()-start
            Path('results.json').write_text(json.dumps(r,separators=(',',':'),allow_nan=False)+'\n')
    check['max_volume_error']=max(abs(cell(P,e)[2]-1) for P in (2,4)
                                 for e in (0,.001,-.001,.0005,-.0005,.002,-.002,.004,-.004,.008,-.008,.01,-.01))
    r['cpu']=time.process_time()-start
    print(check,flush=True)
    Path('results.json').write_text(json.dumps(r,separators=(',',':'),allow_nan=False)+'\n')

if __name__=='__main__': run()
