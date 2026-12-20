"""P16. Run with src/ on PYTHONPATH. Single CPU worker."""
import os
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']: os.environ[key]='1'
import time,sys,json
import exgc129 as K
import numpy as np
start=time.process_time()
m,w=np.array(K.FL).T
def shape(n,r,b):
    j=np.minimum(np.arange(n),n-np.arange(n))
    a=np.maximum(1-j/abs(r),0)
    if r<0:a=(1-np.cos(np.pi*a))/2
    return -b*(a-a.mean())/(1-a.mean())
def engine(v,eta=0.):
    n=len(v)
    gs=[np.diag(np.exp(np.array([-2-4*eta,-2+2*eta,-2+2*eta,6])*x)) for x in v]
    G=np.array([K.X.gexact(K.E.S4,g) for g in gs])
    M,d=K.E.build(np.zeros(3),G)
    val,U=np.linalg.eigh(M)
    S=(U*np.sqrt(val))@U.conj().T
    I=(U/np.sqrt(val))@U.conj().T
    V=K.Vmat(np.zeros(3),gs)
    mask=np.tile(K.TAU,(n,1))
    odd=mask.sum(1)%2==1
    X=np.ix_(odd,~odd)
    basis=[]
    for j in range(4):
        D=d if j==0 else (d-K.E.build(np.eye(3)[j-1]*np.pi,G)[1])/2
        A=S@D@I
        basis.append((A[X],A.conj().T[X]))
    def solve(k):
        phase=np.exp(1j*k)
        h=np.r_[1,(phase-1)/np.sqrt((2+np.cos(k))/3)]
        B=sum(a*c-b*c.conjugate() for (a,b),c in zip(basis,h))
        t=np.prod(np.where(mask[:,1:]==0,(1+phase)/2,1),axis=1)
        C=V[X]*t[odd,None].conj()*t[None,~odd]
        def cost(Y):
            l=np.linalg.eigvalsh(Y.conj().T@Y)
            return -np.log(l[:,None]+m*m).sum(0)
        return np.array([cost(B+C),cost(B)])
    return solve,gs
def run(n,r,b,grids,eta=0.):
    v=shape(n,r,b) if r else K.E.profile(.05,n)/6
    solve,gs=engine(v,eta)
    for L in grids:
        ks=K.ksym(L,.9,True)
        if n==8 and r==1 and L==grids[0]:
            ref=[(np.array([.43,1.05,2.12]),1.)]
            for j in range(2):
                direct=K.W_planar(gs,L,K.FL,spin=not j,ks=ref)
                err=max(abs(direct-solve(ref[0][0])[j]))
                assert err<1e-8,err
                print('reference',j,err,file=sys.stderr)
        z=2*np.pi*np.arange(n)/n
        z2=6*(1-np.cos(z))/(2+np.cos(z))
        a=np.r_[0,v]
        D=np.zeros((2,6)); U=np.zeros((len(a),6))
        for k,c in ks:
            D+=c*solve(k)
            p=6*(1-np.cos(k))/(2+np.cos(k))
            l=np.exp((2+4*eta)*a[:,None])*z2+np.exp((2-2*eta)*a[:,None])*(p[0]+p[1])+np.exp(-6*a[:,None])*p[2]
            U-=8*c*np.log(l[:,:,None]+m*m).sum(1)
            if time.process_time()-start>3000: raise SystemExit('partial cap')
        flat=sum(c*solve0(k)[0] for k,c in ks) if r==1 else U[0]
        err=float(np.max(abs(flat-U[0]))/(n*L**3))
        assert err<1e-9
        print(json.dumps(dict(n=n,eta=eta,r=r,b=b,L=L,raw=((D-U[0])@w/L**3).tolist(),
            lno=((D-U[1:].mean(0))@w/L**3).tolist(),flatErr=err,det=(D/L**3).tolist(),
            flat=(U[0]/L**3).tolist(),local=(U[1:].mean(0)/L**3).tolist(),cpu=time.process_time()-start)),flush=True)
if __name__=='__main__':
    for n in map(int,sys.argv[1].split(',')):
        solve0,_=engine(np.zeros(n))
        for r in map(int,sys.argv[3].split(",")):
            for eta in map(float,sys.argv[4].split(',')):
                run(n,r,.7 if r else .05/6,list(map(int,sys.argv[2].split(','))),eta)
