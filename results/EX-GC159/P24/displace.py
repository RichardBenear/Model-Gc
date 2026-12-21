"""P24. Adapted from P23. Run with src on PYTHONPATH."""
import time,json,sys
import exgc129 as K
import numpy as np
t0=time.process_time()
X=K.X
Y=K.E.Y
S=K.E.S4
fm,fw=np.array(K.FL).T
fm=fm**2
pm=np.array([0,.4,.5,.6])**2
pw=np.array([1,-5,64/11,-20/11])
idx=[np.flatnonzero(np.array(S['deg'])==i) for i in range(3)]
adj=X.adj
def dot(x,y):return (x.conj()*y).real.sum((1,2))
def sq(x):return dot(x,x)
def pick(x,i,j):return x[:,idx[i][:,None],idx[j]]
def base(p):
    r=Y.flat_mu('W',4,p)**.5
    d=X.dmat(S,p)
    a=r[:,:,None]*d/r[:,None,:]
    return r,d,a,a-adj(a),Y.Ehat2('W',p)
def first(h):
    # derivative of induced inverse metric on exterior powers
    step=1e-5
    return (X.gexact(S,K.expm_sym(step*h))-X.gexact(S,K.expm_sym(-step*h)))/(2*step)
def kernel(p,q,h,B,C):
    r,d,a,D,F=B
    t,e,b,E,G=C
    M=Y.Bgen('W',4,p,q,first(h))
    R=M/(t[:,:,None]+r[:,None,:])
    U=R/r[:,None,:]
    V=adj(R)/t[:,None,:]
    f=U@a-b@U
    g=V@b-a@V
    H0=f-adj(g)
    spin=K.P.VRp(p,q,h,1.)
    # One transfer. The other gives the same integrated trace by inversion.
    # Local second metric derivatives cancel against uniform response.
    L=-(adj(R)@R)/(r[:,:,None]+r[:,None,:])/r[:,None,:]
    con=L@a-a@L-g@U
    ff=F[:,None]+fm
    gg=G[:,None]+fm
    # separate Hodge, interference and pure connection
    c=-4*dot(D,con)
    ef=E@H0@D
    es=E@spin@D
    a0=(1/(ff*gg))@fw
    a2=(1/(ff*gg))@(fw*fm)
    hodge=c*((1/ff)@fw)-dot(H0,ef)*a0-sq(H0)*a2
    cross=-2*(dot(spin,ef)*a0+dot(spin,H0)*a2)
    pure=-dot(spin,es)*a0-sq(spin)*a2
    N=M/t[:,:,None]/r[:,None,:]
    H=pick(N,1,1);J=pick(N,2,2)
    x=pick(a,1,0);y=pick(b,1,0)
    u=adj(y)@H;v=H@x
    W=adj(pick(b,2,1))@J@pick(a,2,1)+v@adj(x)+y@u
    assert np.all(F>0) and np.all(G>0)
    ff=F[:,None]+pm
    gg=G[:,None]+pm
    em=(.5*(sq(u)[:,None]/ff+sq(v)[:,None]/gg+sq(H)[:,None])+
        (sq(u@x)[:,None]-.5*(sq(W)[:,None]+2*dot(W,H)[:,None]*pm+sq(H)[:,None]*pm**2))/(ff*gg))@pw
    return np.stack([hodge,cross,pure,em],1)
A=np.diag([0.,-.5,-.5,1])
B=np.diag([1.,-1/3,-1/3,-1/3])
C=np.diag([1.,-1,-1,1])
G=np.diag([1.,0,0,-1])
Z=np.zeros((4,4));Z[0,3]=Z[3,0]=1
TT=np.diag([0.,1,-1,0])
def grid(n,mixed):
    x,w=np.polynomial.legendre.leggauss(n)
    u=(x+1)/2
    k=np.pi*u*u
    w=w*u
    j=np.indices((2*n,n,n,2*n if mixed else n)).reshape(4,-1).T
    j=j[j[:,1]<=j[:,2]]

    wt=np.prod(w[j%n],axis=1)*np.where(j[:,1]==j[:,2],1.,2.)/2
    if mixed:wt*=.5
    assert abs(wt.sum()-1)<1e-12
    return k[j%n]*np.where(j<n,1,-1),wt

N=np.array([2.,0,0,1])/np.sqrt(5)
V=np.array([1.,0,0,-2])/np.sqrt(5)
J=np.outer(N,V)+np.outer(V,N)
P=.6*G+.8*Z
basis=[C,P,J,C+P,C+J,P+J,TT]
def run(n,qs):
    p,w=grid(n,True)
    out=np.zeros((len(qs),len(basis),4))
    for l in range(0,len(w),96):
        z=p[l:l+96]
        L=base(z)
        unif=[kernel(z,0*N,h,L,L) for h in basis]
        for i,Q in enumerate(qs):
            R=base(z+Q*N)
            for j,h in enumerate(basis):
                out[i,j]+=w[l:l+96]@(kernel(z,Q*N,h,L,R)-unif[j])
        if time.process_time()-t0>1240:raise TimeoutError
    return dict(n=n,qs=qs,raw=out.tolist(),cpu=time.process_time()-t0)
from scipy.optimize import brentq
def probe(q,p):
    # Project the two signed equal-eigenvalue blocks.
    r,d,a,D,F=base(p)
    t,e,b,E,H=base(p+q)
    assert max(abs(F-H))<1e-11
    def blocks(W):
        out=[]
        for sign in (1,-1):
            l=(np.eye(16)+sign*1j*E/np.sqrt(H[:,None,None]))/2
            v=(np.eye(16)+sign*1j*D/np.sqrt(F[:,None,None]))/2
            out.append(l@W@v)
        return np.stack(out,axis=1)
    def op(h):
        M=Y.Bgen('W',4,p,q,first(h))
        R=M/(t[:,:,None]+r[:,None,:])
        U=R/r[:,None,:]
        V0=adj(R)/t[:,None,:]
        h0=U@a-b@U-adj(V0@b-a@V0)
        return h0,K.P.VRp(p,q,h,1.)
    # Discrete Cartan transport T=d i_v+i_v d, with the same cell map on all degrees.
    contraction=np.zeros((16,16))
    for u,l,i,sign in S['ups']:contraction[l,u]=sign*V[i]
    T=(e@contraction+contraction@d)/(1j*np.linalg.norm(q))
    chain=max(abs((e@T-T@d)).ravel())
    assert chain<1e-10
    # A cochain basis change F=I+eps*T uses metric F^* M F.
    # Forward block only for a complex Fourier wave. Reverse block chosen zero
    # for this elementary change. Its adjoint is supplied by the metric.
    R=(t[:,:,None]**2*T)/(t[:,:,None]+r[:,None,:])
    U=R/r[:,None,:]
    V0=adj(R)/t[:,None,:]
    delta=U@a-b@U-adj(V0@b-a@V0)
    ctrl=np.linalg.norm(blocks(delta))
    assert ctrl<1e-9
    def stats(x):
        return np.linalg.norm(blocks(x).reshape(len(p),-1),axis=1)
    h0,spin=op(J)
    M=np.stack([blocks(sum(op(h))).ravel() for h in (C,P,J)],axis=1)
    real=np.vstack([M.real,M.imag])
    sv=np.linalg.svd(real,compute_uv=False)
    assert np.linalg.norm(real[:,2])>0
    best=np.linalg.lstsq(real[:,:2],-real[:,2],rcond=None)[0]
    remaining=np.linalg.norm(real@np.r_[best,1])/np.linalg.norm(real[:,2])
    return dict(momenta=p,energyMismatch=max(abs(F-H)),chain=chain,control=ctrl,
                hodge=stats(h0),spin=stats(spin),complete=stats(h0+spin),
                tensor=stats(sum(op(TT))),singular=sv,best=best,remaining=remaining)
def collision(Q):
    q=Q*N
    def d(x):return 6*(1-np.cos(x))/(2+np.cos(x))
    def diff(t,a):return d(t+q[3]/2)-d(t-q[3]/2)+d(a+q[0]/2)-d(a-q[0]/2)
    def momenta(f):
        return np.array([[a*f,x*f,y*f,brentq(diff,-1.7,1.7,args=(a*f,),xtol=1e-14)]
                          for a,x,y in [(.15,.3,.51),(.4,.92,.25),(.65,.56,.8),(-.3,.19,.47)]])-q/2
    return dict(Q=Q,fixed=probe(q,momenta(1.)),soft=probe(q,momenta(Q)))
def extract(arr,Q):
    c,p,j,cp,cj,pj,tt=np.array(arr)/Q**2
    row=np.array([(cj-c-j)/2,(pj-p-j)/2,j])
    matrix=np.array([[c,(cp-c-p)/2,row[0]],[(cp-c-p)/2,p,row[1]],row])
    out={}
    for name,u in dict(fermion=[1,1,1,0],photon=[0,0,0,1],total=[1,1,1,1]).items():
        A=matrix@u/(tt@u)
        out[name]=dict(H=A,TT=tt@u,eigen=np.linalg.eigvalsh(A),
                       wardNorm=np.linalg.norm(A[2]),schur=A[2,2]-A[2,:2]@np.linalg.solve(A[:2,:2],A[:2,2]))
    out['split']=row/tt.sum()
    return out
def encode(v):return json.dumps(v,default=lambda a:a.tolist())
if __name__=='__main__':
    runs=[run(n,[.1,.04]) for n in (12,16)]
    print(encode(dict(runs=runs,probes=[collision(x) for x in (.1,.04,.02)],
                      derived=[extract(a,q) for rec in runs for a,q in zip(rec['raw'],rec['qs'])])))
