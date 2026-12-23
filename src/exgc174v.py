"""EX-GC174V: common-strain/registry compatibility; finite diagnostic matrices.
Run python src/exgc174v.py [output.json]. No physical gravity simulation.
"""
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[k]="1"
import sys, json, platform, time
from pathlib import Path
from itertools import permutations
import numpy as np
import scipy
from numpy.polynomial.legendre import leggauss
from exgc171 import G, G5
from exgc174t import Q, ID, inv, parity
ROOT=Path(__file__).resolve().parents[1]
SEED=17420261225
T=.5
CLASSES={"1+1+1+1+1":[1,1,1,1,1],"2+1+1+1":[2,1,1,1],
 "2+2+1":[2,2,1],"3+1+1":[3,1,1],"3+2":[3,2],"4+1":[4,1],"5":[5]}
SW=np.array([1,0,2,3,4]); CY=np.array([1,2,0,3,4])
def rho(p):return Q.T@np.eye(5)[:,p]@Q
def rep_checks():
    ps=list(permutations(range(5)))
    # Commutant nullity over C from all linear gamma commutators.
    cols=[]
    for i in range(4):
        for j in range(4):
            x=np.zeros((4,4),complex);x[i,j]=1
            cols.append(np.concatenate([(x@g-g@x).ravel() for g in G]))
    sv=np.linalg.svd(np.stack(cols,axis=1),compute_uv=False)
    comm=[max(float(np.linalg.norm(rho(p)@g-g@rho(p))) for g in G) for p in ps]
    return dict(commutant_complex_dim=int(sum(sv<1e-12)),commuting_permutations=int(sum(x<1e-12 for x in comm)),
        commutant_singular=sv.tolist(),min_nontrivial_commutator=float(min(x for x in comm if x>1e-12)),
        permutation_minus_I_min=float(min(np.linalg.norm(rho(p)+np.eye(4)) for p in ps)),
        transposition_eigenvalues=np.linalg.eigvalsh(rho(SW)).tolist())
def ab(p,k):
    p=np.asarray(p)
    s=np.sum(np.sin(p)**2,axis=-1);w=np.sum(1-np.cos(p),axis=-1)
    lam=2*(1-np.cos(k))
    return s+w*w+T*(T+w)*lam,1+w+T*lam/2
def delta(a,b,L,theta):
    x=2*L*np.arcsinh(np.sqrt(a/(4*b)))
    z=np.exp(-x)
    return np.log1p(2*z*(1-np.cos(theta))/(-np.expm1(-x))**2)
def angles(c):
    xs=[2*np.pi*j/m for m in c for j in range(m)]
    xs.remove(0.)
    return xs
def odd(c):return (5-len(c))%2
def calc_cycle(p,L,n,c,equal=False,direct=False):
    def one(k,theta):
        a,b=ab(p,k)
        if direct:
            j=np.arange(L)
            return float(np.log(a+2*b*(1-np.cos((2*np.pi*j+theta)/L))).sum()
                         -np.log(a+2*b*(1-np.cos(2*np.pi*j/L))).sum())
        return float(delta(a,b,L,theta))
    kb=2*np.pi*np.arange(n)/n
    kf=(2*np.pi*np.arange(n)+(0 if equal else np.pi))/n
    db=.5*sum(one(k,th) for k in kb for th in angles(c))
    ferm=-2*sum(one(k,np.pi) for k in kf) if odd(c) else 0.
    return dict(boson=db,fermion_parity=ferm,total_neutral=db,total_parity=db+ferm)
def point_checks():
    rows=[];err=0;eq=[]
    for n in (4,8,12):
        for L in (3,5,9,16,32):
            for p in ([.1,0,0],[np.pi/2,0,0],[np.pi/2]*3):
                for name,c in CLASSES.items():
                    z=calc_cycle(p,L,n,c)
                    rows.append(dict(n=n,L=L,p=p,cls=name,**z))
                    if n==4 and L in (3,9):
                        other=calc_cycle(p,L,n,c,direct=True)
                        err=max(err,max(abs(z[k]-other[k]) for k in z))
                    if n==4 and L==3 and p[0]==.1:
                        eq.append(dict(cls=name,**calc_cycle(p,L,n,c,equal=True)))
    return rows,err,eq
def quadrature(q):
    x,w=leggauss(q); x=(x+1)*np.pi/2;w=w/2
    ss=np.sin(x)**2; ww=1-np.cos(x)
    s=(ss[:,None,None]+ss[None,:,None]+ss[None,None,:]).ravel()
    W=(ww[:,None,None]+ww[None,:,None]+ww[None,None,:]).ravel()
    weights=(w[:,None,None]*w[None,:,None]*w[None,None,:]).ravel()
    # Angle averages for every conjugacy class; reduce conjugate angles.
    th=np.array([np.pi,2*np.pi/3,np.pi/2,2*np.pi/5,4*np.pi/5])
    coeff={}
    for name,c in CLASSES.items():
        v=np.zeros(len(th))
        for a in angles(c):
            if abs(a)<1e-12:continue
            a=min(a,2*np.pi-a)
            v[np.argmin(abs(th-a))]+=1
        coeff[name]=v
    out=[]
    for n in (4,8,12):
        for L in (3,5,9,16,32):
            integ=np.zeros(len(th)); f=0.
            for phase in (0,np.pi):
                for j in range(n):
                    k=(2*np.pi*j+phase)/n; lam=2*(1-np.cos(k))
                    a=s+W*W+T*(T+W)*lam; b=1+W+T*lam/2
                    y=2*L*np.arcsinh(np.sqrt(a/(4*b)))
                    z=np.exp(-y); g=2*z/(-np.expm1(-y))**2
                    if phase==0:
                        for idx,h in enumerate(th):
                            integ[idx]+=.5*float(np.sum(weights*np.log1p(g*(1-np.cos(h)))))
                    else:
                        f-=2*float(np.sum(weights*np.log1p(2*g)))
            for name,c in CLASSES.items():
                B=float(coeff[name]@integ); F=f if odd(c) else 0.
                out.append(dict(n=n,L=L,cls=name,boson=B,fermion_parity=F,total_neutral=B,total_parity=B+F))
    return out
def local_cases(L,rng):
    n=L*L
    # link id [direction][source site], src = x*L+y
    def dst(s,d):
        x,y=divmod(s,L)
        return ((x+1)%L)*L+y if d==0 else x*L+(y+1)%L
    def ids():return np.tile(ID,(2,n,1))
    cases={"identity":ids()}
    charts=[rng.permutation(5) for _ in range(n)]
    gauge=ids()
    for d in range(2):
        for s in range(n):gauge[d,s]=charts[dst(s,d)][inv(charts[s])]
    cases["site_gauge_flat"]=gauge
    seam=ids()
    for y in range(L):seam[0,(L-1)*L+y]=SW
    cases["seam_transposition"]=seam
    for name,p in (("single_transposition",SW),("single_3cycle",CY)):
        a=ids();a[0,0]=p;cases[name]=a
    a=ids();a[0,0]=SW;a[1,L+1]=SW;cases["two_transpositions"]=a
    cases["random_permutations"]=np.array([[rng.permutation(5) for _ in range(n)] for _ in range(2)])
    return cases,dst
def plaquettes(a,L,dst):
    bad=0; oddbad=0
    for s in range(L*L):
        p=a[1,dst(s,0)][a[0,s]]; q=a[0,dst(s,1)][a[1,s]]
        if not np.array_equal(p,q):bad+=1
        if parity(p)!=parity(q):oddbad+=1
    return bad,oddbad
def wx(a,L,dst,kind,p):
    dim=4 if kind=="rho" else 1
    n=L*L*dim
    C=[];W=np.zeros((n,n),complex)
    for d in range(2):
        S=np.zeros((n,n))
        for s in range(L*L):
            v=dst(s,d)
            block=rho(a[d,s]) if kind=="rho" else np.array([[parity(a[d,s]) if kind=="sign" else 1.]])
            S[dim*v:dim*(v+1),dim*s:dim*(s+1)]=block
        C.append((S-S.T)/2);W+=np.eye(n)-(S+S.T)/2
    for x in p:
        C.append(1j*np.sin(x)*np.eye(n));W+=(1-np.cos(x))*np.eye(n)
    return C,W
def scalar(C,W,k):
    lam=2*(1-np.cos(k))
    return sum(c.conj().T@c for c in C)+W@W+T*lam*(T*np.eye(len(W))+W)
def spinor(C,W,k):
    I=np.eye(len(W));I4=np.eye(4)
    A=sum(np.kron(c,g) for c,g in zip(C,G))-1j*T*np.sin(k)*np.kron(I,G5)
    B=np.kron(W+T*(1-np.cos(k))*I,I4)
    return B+A
def rem_check(C,W,k,D):
    def comm(a,b):return a@b-b@a
    R=sum(np.kron(comm(W,c),g) for c,g in zip(C,G))
    R-=sum(np.kron(comm(C[i],C[j]),G[i]@G[j]) for i in range(4) for j in range(i+1,4))
    X=D.conj().T@D-np.kron(scalar(C,W,k),np.eye(4))
    return float(np.linalg.norm(X)),float(np.max(abs(X-R)))
def local_values(a,L,dst,n,p):
    cb,wb=wx(a,L,dst,"rho",p)
    cs,ws=wx(a,L,dst,"sign",p)
    ci,wi=wx(a,L,dst,"neutral",p)
    b=0.; fs=0.; fi=0.; mine=1e9; rem=0.; remerr=0.
    for j in range(n):
        kb=2*np.pi*j/n; kf=kb+np.pi/n
        V=scalar(cb,wb,kb); ev=np.linalg.eigvalsh(V); mine=min(mine,float(min(ev)))
        if min(ev)<=0:raise ValueError("spectator IR control failed")
        b+=.5*float(np.log(ev).sum())
        D=spinor(cs,ws,kf); fs-=float(np.linalg.slogdet(D)[1])
        Di=spinor(ci,wi,kf);fi-=float(np.linalg.slogdet(Di)[1])
        nr,er=rem_check(cs,ws,kf,D); rem=max(rem,nr);remerr=max(remerr,er)
    # Same-central transport, equal internal twist diagnostic (not rho in scalar sector).
    cc=scalar(cs,ws,np.pi/n)
    D=spinor(cs,ws,np.pi/n)
    match=float(np.max(abs(np.sort(np.linalg.eigvalsh(D.conj().T@D))-np.repeat(np.linalg.eigvalsh(cc),4))))
    return dict(b=b,sign_f=fs,neutral_f=fi,min_scalar_eig=mine,spin_curvature_norm=rem,expansion_error=remerr,
        equal_twist_central_spectrum_mismatch=match)
def locals_test():
    L=3;rng=np.random.default_rng(SEED)
    cases,dst=local_cases(L,rng); out=[]
    for n in (4,8):
        for p in ([.1,0],[np.pi/2,0],[np.pi/2,np.pi/2]):
            base=local_values(cases["identity"],L,dst,n,p)
            for name,a in cases.items():
                v=local_values(a,L,dst,n,p); b=v["b"]-base["b"];f=v["sign_f"]-base["sign_f"]
                neu=v["neutral_f"]-base["neutral_f"]
                pl,oddpl=plaquettes(a,L,dst)
                seamerr=0.
                if name=="seam_transposition":
                    cc=[calc_cycle([2*np.pi*j/L,*p],L,n,[2,1,1,1]) for j in range(L)]
                    seamerr=max(abs(b-sum(x["boson"] for x in cc)),abs(f-sum(x["fermion_parity"] for x in cc)))
                out.append(dict(n=n,p=p,case=name,nontrivial_plaquettes=pl,odd_plaquettes=oddpl,
                    boson=b,parity_fermion=f,neutral_fermion=neu,total_parity=b+f,total_neutral=b+neu,
                    seam_formula_error=seamerr,**v))
    return out
def run():
    start=time.process_time();rep=rep_checks();points,err,eq=point_checks()
    quad={str(q):quadrature(q) for q in (16,32,64)}
    loc=locals_test()
    check=dict(rep=rep['commutant_complex_dim']==1 and rep['commuting_permutations']==1,
        circle_direct=err<1e-10,neutral_circle=all(x['total_neutral']>=-1e-12 for x in points),
        local_expansion=max(x['expansion_error'] for x in loc)<1e-10,
        flat_gauge=max(max(abs(x['boson']),abs(x['parity_fermion'])) for x in loc if x['case']=='site_gauge_flat')<1e-9,
        flat_central=max(x['equal_twist_central_spectrum_mismatch'] for x in loc if x['nontrivial_plaquettes']==0)<1e-10,
        seam=max(x['seam_formula_error'] for x in loc)<1e-9)
    return dict(study="EX-GC174V",seed=SEED,t=T,r=1,representation=rep,pointwise=points,point_direct_maxerr=err,equal_twist=eq,
        quadratures=quad,local=loc,checks=check,pass_all=all(check.values()),process_cpu_seconds=time.process_time()-start,
        platform=platform.platform(),python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,processes=1,numerical_threads=1)
if __name__=="__main__":
    r=run();out=Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/"results/EX-GC174/EX-GC174V_desk.json"
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n",encoding="utf8")
    print("checks",r["checks"],"cpu seconds",r["process_cpu_seconds"])
    sys.exit(0 if r["pass_all"] else 1)

