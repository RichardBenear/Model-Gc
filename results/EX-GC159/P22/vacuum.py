"""P22. Run with src on PYTHONPATH and P17/model17.py present."""
import sys,time,json,itertools
from pathlib import Path
if __file__!='<stdin>':
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'P17'))
from model17 import Model,K,np,t0,logs
X=K.X
S=K.E.S4
m2=np.array([0.,.4,.5,.6])**2
w=np.linalg.solve(np.array([m2**j for j in range(4)])[:3,1:],[-1,0,0])
w=np.r_[1,w]
assert max(abs(w@m2**j) for j in range(3))<1e-12
orient=S['orient']
idx=[np.flatnonzero(np.array(S['deg'])==j) for j in range(3)]
def adj(a):return a.swapaxes(-1,-2).conj()
def norm(a):return np.sum(abs(a)**2,axis=(-1,-2))
def flat(p):
    mu=(2+np.cos(p))/3
    f=(np.exp(1j*p)-1)/np.sqrt(mu)
    blocks=[]
    for j in [0,1]:
        d=np.zeros((len(p),len(idx[j+1]),len(idx[j])),complex)
        for u,l,i,s in S['ups']:
            if u in idx[j+1]:d[:,list(idx[j+1]).index(u),list(idx[j]).index(l)]=s*f[:,i]
        blocks.append(d)
    a,b=blocks
    F=norm(a)
    assert np.max(abs(b@a))<1e-12
    assert np.max(abs(adj(b)@b+a@adj(a)-F[:,None,None]*np.eye(4)))<1e-11
    return a,b,F
def vertex(p,r,h,j):
    # Exact diagonal Whitney metric derivative in the flat orthonormal basis
    z=p[:,0];y=r[:,0]
    u=(2*np.cos((y-z)/2)+np.cos((y+z)/2))/np.sqrt((2+np.cos(y))*(2+np.cos(z)))
    return np.stack([-sum(h[i] for i in orient[l])*(np.exp(.5j*(y-z)) if 0 in orient[l] else u) for l in idx[j]],1)
def kernels(p,r,h,P,R):
    a,b,F=P
    c,d,G=R
    V=vertex(p,r,h,1)
    Z=vertex(p,r,h,2)
    ca=adj(c)*V[:,None,:]
    va=V[:,:,None]*a
    U=adj(d)@(Z[:,:,None]*b)+va@adj(a)+c@ca
    A=norm(U)
    B=2*np.sum(((U.diagonal(axis1=1,axis2=2)*V.conj()).real),1)
    C=(abs(V)**2).sum(1)
    ghost=norm(ca@a)
    f=F[:,None]+m2
    g=G[:,None]+m2
    return .5*(norm(ca)[:,None]/f+norm(va)[:,None]/g+C[:,None])+(ghost[:,None]-.5*(A[:,None]+B[:,None]*m2+C[:,None]*m2**2))/(f*g)
def em(n,L,q):
    u=(np.arange(L//2)+.5)*2*np.pi/L
    k=u-.9*np.sin(u)
    t=2*(1-.9*np.cos(u))/L
    tri=np.array(list(itertools.product(range(len(k)),repeat=3)))
    p=np.column_stack((np.tile(2*np.pi*np.arange(n)/n,len(tri)),np.repeat(k[tri],n,axis=0)))
    wt=np.repeat(t[tri].prod(1)/n,n)
    assert abs(wt.sum()-1)<1e-12
    out=np.zeros((2,4))
    for l in range(0,len(p),4096):
        s=p[l:l+4096];r=s+[q,0,0,0]
        P=flat(s);R=flat(r)
        for i,h in enumerate([[0,-.5,-.5,1],[1,-1/3,-1/3,-1/3]]):
            out[i]+=wt[l:l+4096]@(kernels(s,r,h,P,R)-kernels(s,s,h,P,P))
    return out
def ferm(n,L,h=.0002):
    if n>=32:
        import longmodel
        M=longmodel.Model(n,L)
        P=np.kron(np.eye(2),np.cos(2*np.pi*np.arange(n)/n))
        h=.002
        H=np.array([M.eval(h*y,P=P)[1]*2/(n*h) for y in P])
        assert np.max(abs(H-H.T))<1e-7
        return {1:(H+H.T)/2}
    M=Model(n,L)
    cols=np.array([(M.eval(x)[1]-M.eval(-x)[1])/(2*h) for x in h*np.eye(2*n)[[0,n]]])
    H=np.fft.fft(cols.reshape(2,2,n),axis=-1).transpose(2,1,0)
    assert np.max(abs(H-H.conj().transpose(0,2,1)))<2e-7
    return (H.real+H.real.transpose(0,2,1))/2
def matrix(t,s):return np.array([[t,t/3],[t/3,s+t/9]])
def diag(H):
    t=H[0,0]; s=np.array([-1/3,1])@H@np.array([-1/3,1])
    x=np.linalg.inv(H)[:,0]
    return dict(H=H,eigen=np.linalg.eigvalsh(H),TTdiag=t*4/3,scalar=s,cross=H[0,1]-t/3,
                clock=x[0],gamma=(1+x[1]/x[0])/2,rDiag=x[0]*t*4/3)
def sweep(n,L,J,modes):
    H=ferm(n,L)
    out=[]
    for j in modes:
        vals=em(n,J,2*np.pi*j/n)
        A=matrix(*(vals@w));B=matrix(*vals[:,0])
        out.append(dict(n=n,L=L,J=J,j=j,terms=vals,ferm=diag(H[j]),photon=diag(A),
                       both=diag(H[j]+A),bare=diag(B),bothBare=diag(H[j]+B)))
        if time.process_time()-t0>1100:raise TimeoutError
    return out
def direct(n,k,h,eps):
    # Independent dense Whitney evaluation in the cell basis
    gs=[np.diag(np.exp(x*h)) for x in eps*np.cos(2*np.pi*np.arange(n)/n)]
    def W(g,alpha=1.):
        M,d=K.E.build(k,[X.gexact(S,y) for y in g])
        v,U=np.linalg.eigh(M)
        D=((U*np.sqrt(v))@U.conj().T)@d@((U/np.sqrt(v))@U.conj().T)
        ix=[(16*np.arange(n)[:,None]+a).ravel() for a in idx]
        a=D[np.ix_(ix[1],ix[0])];b=D[np.ix_(ix[2],ix[1])]
        assert np.max(abs(b@a))<1e-10
        l=np.linalg.eigvalsh(adj(a)@a)
        y=np.linalg.eigvalsh(adj(b)@b+a@adj(a)/alpha)
        return .5*np.log(y[:,None]+m2).sum(0)-np.log(l[:,None]+m2).sum(0)+.5*n*np.log(alpha)
    val=W(gs)
    gauge=abs(val[0]-W(gs,2.3)[0])
    assert gauge<1e-10
    p=np.column_stack((np.arange(n)*2*np.pi/n,np.tile(k,(n,1))))
    r=p+[2*np.pi/n,0,0,0]
    P=flat(p)
    F=(kernels(p,r,h,P,flat(r))-kernels(p,p,h,P,P)).mean(0)
    flaterr=np.max(abs(W([np.eye(4)]*n)-np.log(P[2][:,None]+m2).sum(0)))
    assert flaterr<1e-10
    local=np.array([np.log(((abs(P[0][:,:,0])**2)@(1/g.diagonal()[[orient[l][0] for l in idx[1]]]))[:,None]+m2).sum(0) for g in gs]).mean(0)
    exact=4*(val-local)/n/eps**2
    err=max(abs(exact-F))
    assert err<2e-6
    return dict(eps=eps,dense=exact,formula=F,error=err,gauge=gauge,flat=flaterr)
def dump(obj):print(json.dumps(obj,default=lambda x:x.tolist()),flush=True)
dump(dict(weights=w,checks=[direct(8,np.array([.34,.58,.29]),np.array(h),eps) for h in [[0,-.5,-.5,1],[1,-1/3,-1/3,-1/3]] for eps in [.004,.002]]))
for n,L,J,modes in [(16,16,20,[1]),(16,20,32,range(1,9)),(24,16,24,[1]),(32,12,24,[1]),(32,16,32,[1]),(64,12,24,[1]),(64,16,32,[1])]:
    dump(dict(cpuStart=time.process_time()-t0,rows=sweep(n,L,J,modes),cpu=time.process_time()-t0))
