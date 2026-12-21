"""P23. Run with src on PYTHONPATH."""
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
    Z=f-adj(g)+K.P.VRp(p,q,h,1.)
    # One transfer. The other gives the same integrated trace by inversion.
    # Local second metric derivatives cancel against uniform response.
    L=-(adj(R)@R)/(r[:,:,None]+r[:,None,:])/r[:,None,:]
    con=L@a-a@L-g@U
    ff=F[:,None]+fm
    gg=G[:,None]+fm
    fer=(-4*dot(D,con)[:,None]/ff-(dot(Z,E@Z@D)[:,None]+sq(Z)[:,None]*fm)/(ff*gg))@fw
    N=M/t[:,:,None]/r[:,None,:]
    H=pick(N,1,1);J=pick(N,2,2)
    x=pick(a,1,0);y=pick(b,1,0)
    u=adj(y)@H;v=H@x
    W=adj(pick(b,2,1))@J@pick(a,2,1)+v@adj(x)+y@u
    if np.any(F==0) or np.any(G==0):return np.stack([fer,np.zeros_like(fer)],1) # fermion-only reference grid
    ff=F[:,None]+pm
    gg=G[:,None]+pm
    em=(.5*(sq(u)[:,None]/ff+sq(v)[:,None]/gg+sq(H)[:,None])+
        (sq(u@x)[:,None]-.5*(sq(W)[:,None]+2*dot(W,H)[:,None]*pm+sq(H)[:,None]*pm**2))/(ff*gg))@pw
    return np.stack([fer,em],1)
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
    if mixed:j=j[j[:,0]<=j[:,3]]
    wt=np.prod(w[j%n],axis=1)*np.where(j[:,1]==j[:,2],1.,2.)/2
    if mixed:wt*=np.where(j[:,0]==j[:,3],.5,1.)
    assert abs(wt.sum()-1)<1e-12
    return k[j%n]*np.where(j<n,1,-1),wt
def run(n,mixed,qs):
    p,w=grid(n,mixed)
    basis=[C,Z,C+Z,G,TT] if mixed else [A,B,Z]
    direction=np.array([1,0,0,1])/np.sqrt(2) if mixed else np.array([1,0,0,0])
    result=np.zeros((len(qs),len(basis),2))
    for l in range(0,len(w),128):
        z=p[l:l+128]
        P=base(z)
        unif=[kernel(z,np.zeros(4),h,P,P) for h in basis]
        for i,Q in enumerate(qs):
            q=Q*direction
            R=base(z+q)
            for j,h in enumerate(basis):
                result[i,j]+=w[l:l+128]@(kernel(z,q,h,P,R)-unif[j])
        if time.process_time()-t0>1230:raise TimeoutError
    record=dict(n=n,mixed=mixed,qs=qs,cost=result.tolist(),cpu=time.process_time()-t0)
    print(json.dumps(record),flush=True)
    return record
def shiftcheck():
    n=8
    k=np.array([.23,.35,.18])
    q=np.array([2*np.pi/n,0,0,0])
    p=np.c_[np.arange(n)*q[0],np.tile(k,(n,1))]
    p=np.vstack([p,-p])
    P=base(p)
    lin=(kernel(p,q,Z,P,base(p+q))-kernel(p,0*q,Z,P,P))[:,0].mean()
    def cost(g):return K.W_planar(g,1,K.FL,ks=[(k,1.)])@fw
    for eps in [.01,.005]:
        g=[K.expm_sym(Z*t) for t in eps*np.cos(np.arange(n)*q[0])]
        dense=(cost(g)-np.mean([cost([y]*n) for y in g]))*4/n/eps**2
        print(json.dumps(dict(dense=dense,linear=lin,eps=eps,cpu=time.process_time()-t0)),flush=True)
shiftcheck()
def validation():
    for i,L in enumerate([16,20]):
        n=16
        if i==0:
            pts=K.ksym(L,.9,True)
            y,w=map(np.array,zip(*pts))
            w=w/L**3
        else:
            u=(np.arange(L//2)+.5)*2*np.pi/L
            ix=np.indices((L//2,)*3).reshape(3,-1).T
            ix=ix[ix[:,0]<=ix[:,1]]
            y=(u-.9*np.sin(u))[ix]
            w=np.prod((2*(1-.9*np.cos(u))/L)[ix],1)*np.where(ix[:,0]==ix[:,1],1,2)
        p=np.c_[np.tile(2*np.pi*np.arange(n)/n,len(w)),np.repeat(y,n,axis=0)]
        w=np.repeat(w/n,n)
        q=np.array([2*np.pi/n,0,0,0])
        v=np.zeros(2)
        for l in range(0,len(w),128):
            z=p[l:l+128]
            P=base(z);R=base(z+q)
            for j,h in enumerate([A,B]):
                v[j]+=w[l:l+128]@(kernel(z,q,h,P,R)-kernel(z,q*0,h,P,P))[:,i]
        ref=np.array([[2.8924702041955924e-5,-1.4722610180038483e-4],[-3.068311584863981e-5,2.381314685163602e-5]])[i]
        print(json.dumps(dict(sector=i,values=v.tolist(),error=(v-ref).tolist(),cpu=time.process_time()-t0)),flush=True)
validation()
def summarize(runs):
    for a,b in zip(runs[::2],runs[1::2]):
        for i,q in enumerate(a['qs']):
            for name,coef in [('fermion',[1,0]),('photon',[0,1]),('sum',[1,1])]:
                t,s,g=np.array(a['cost'][i])@coef/q**2
                c,d,p,y,wave=np.array(b['cost'][i])@coef/q**2
                cross=(p-c-d)/2
                print(json.dumps(dict(n=a['n'],Q=q,sector=name,staticTT=4*t/3,
                    mixedTT=wave,staticGauge=g/(4*t/3),mixedGauge=y/wave,
                    clock=(4*t/9+s)/(4*t/3),shift=d/wave,
                    coupling=cross/wave,detOverTT2=(c*d-cross**2)/wave**2,
                    mixedBlock=[[c,cross],[cross,d]])),flush=True)
runs=[]
for n in (12,16):
    for mixed in (False,True):runs.append(run(n,mixed,[.1,.04]))
summarize(runs)
