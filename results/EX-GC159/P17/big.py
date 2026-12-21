"""GC159 P17. Put src on PYTHONPATH."""
import os
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[k]='1'
import time,sys,json
import exgc129 as K
import numpy as np
from scipy.linalg import block_diag
from scipy.optimize import root
t0=time.process_time()
m,w=np.array(K.FL).T
def emit(**kw):print(json.dumps(dict(cpu=time.process_time()-t0,**kw),default=lambda a:a.tolist()),flush=True)
def logs(x):
    a,b=np.split(x,2,axis=-1)
    return np.stack((b,-(a+b)/2,-(a+b)/2,a),axis=-1)
class Model:
    def __init__(self,n,L,raw=False):
        self.n=n; self.L=L; self.raw=raw
        tau=K.TAU
        self.ks=K.ksym(L,.9,True)
        p,c=zip(*self.ks); p=np.array(p)
        self.w=np.array(c)/L**3
        f=2*np.sin(p/2)/np.sqrt((2+np.cos(p))/3)
        self.p2=np.c_[np.ones(len(p)),f]
        z=2*np.pi*np.arange(n)/n
        self.unif=np.concatenate([np.broadcast_to((6*(1-np.cos(z))/(2+np.cos(z)))[None,:,None],(len(p),n,1)),np.broadcast_to(f[:,None,:]**2,(len(p),n,3))],2)
        self.edges=K.E.S4['ups']
        self.perm=[];sc=[]
        for u,l,i,s in self.edges:
            sc.append(self.p2[:,i])
            if not i:sc.append(np.prod(np.where(tau[u,1:]==0,np.cos(p/2)**2,1),1))
        self.sc=np.array(sc).T.copy()
        self.o=np.flatnonzero(tau.sum(1)%2);self.e=np.flatnonzero(tau.sum(1)%2==0)
        self.C=np.array([K.G.SIGN*.5*K.LR[j,0,j] for j in range(1,4)])
        self.I=np.eye(n);self.F=np.roll(self.I,-1,axis=0)
        self.D=self.F-self.I
        self.avg=(self.F+self.I)*.5
    def basis(self,x):
        n=self.n; h=logs(x);g=np.exp(h)
        weights=np.exp(-h@K.TAU.T).transpose(0,2,1)
        diag=weights[...,None]*self.I
        M=diag.copy()
        z=diag[:,:8]
        M[:,:8]=(z+self.F.T@z@self.F)/3+(z@self.F+self.F.T@z)/6
        e,U=np.linalg.eigh(M)
        S=(U*np.sqrt(e)[...,None,:])@U.swapaxes(-1,-2)
        T=(U/np.sqrt(e)[...,None,:])@U.swapaxes(-1,-2)
        omega=-(np.roll(g,-1,axis=1)-np.roll(g,1,axis=1))[:,:,1:]/(4*g[:,:,1:]*np.sqrt(g[:,:,:1]))
        blocks=[]
        for u,l,i,s in self.edges:
            B=s*S[:,u]@(self.D if not i else self.I)@T[:,l]
            blocks.append(B if u in self.o else -B.transpose(0,2,1))
            if not i:
                v=(omega@self.C[:,u,l])[...,None]*self.avg
                blocks.append(v if u in self.o else -v.transpose(0,2,1))
        return np.stack(blocks,1)
    def eval(self,x,grad=True,P=None):
        if time.process_time()-t0>3000:raise RuntimeError('batch cap')
        n=self.n;eps=1e-5
        if P is None:P=np.eye(2*n)
        step=eps*P
        b=self.basis(x[None])
        h=logs(x);R=np.exp(-h)
        val=0.;gb=np.zeros_like(b[0]);gh=np.zeros_like(h)
        for lo in range(0,len(self.w),6):
            ix=slice(lo,lo+6);sc=self.sc[ix];cw=self.w[ix]
            Y=np.zeros((len(cw),8,n,8,n))
            pairs=[];k=0
            for u,l,i,s in self.edges:
                if not u in self.o:u,l=l,u
                y=Y[:,u//2,:,l//2,:]
                # Each consecutive orientation pair contains exactly one of each parity.
                y[:]=sc[:,k,None,None]*b[0,k];pairs.append((u//2,l//2));k+=1
                if not i:
                    y+=sc[:,k,None,None]*b[0,k];pairs.append((u//2,l//2));k+=1
            Y=Y.reshape(-1,8*n,8*n)
            ev,U=np.linalg.eigh(Y.transpose(0,2,1)@Y)
            a=ev[:,:,None]+m*m
            val-=cw@((np.log(a)@w).sum(1))
            if grad:
                ds=((1/a)@w)*(-2*cw[:,None])
                A=((Y@U)*ds[:,None,:]@U.transpose(0,2,1)).reshape(-1,8,n,8,n)
                for k,(i,j) in enumerate(pairs):gb[k]+=np.einsum('b,bij->ij',sc[:,k],A[:,i,:,j,:])
            if not self.raw:
                mom=self.unif[ix];a=(mom@R.T)[...,None]+m*m
                val+=8/n*(cw@((np.log(a)@w).sum((1,2))))
                if grad:gh-=8/n*R*np.einsum('b,bzi,bzj->ij',cw,(1/a)@w,mom)
        if not grad:return val
        dx=np.empty(len(P))
        for j in range(0,len(P),4):
            r=step[j:j+4]
            a,b=np.split(self.basis(np.vstack([x+r,x-r])),2)
            dx[j:j+4]=np.einsum('pijk,ijk->p',a-b,gb)/(2*eps)
        dx+=P@np.r_[gh[:,3]-gh[:,1:3].mean(1),gh[:,0]-gh[:,1:3].mean(1)]
        return val,dx
def gate(n,L):
    model=Model(n,L)
    x=np.random.default_rng(43).normal(size=2*n)*.22
    d=np.random.default_rng(44).normal(size=2*n)
    gs=[np.diag(np.exp(h)) for h in logs(x)]
    ref=K.W_planar(gs,L,K.FL,ks=model.ks)@w/L**3
    model.raw=True
    val,dx=model.eval(x)
    model.raw=False
    v,g=model.eval(x)
    h=.0001
    fd=(model.eval(x+h*d,False)-model.eval(x-h*d,False))/(2*h)
    emit(ref=ref,val=val,err=val-ref,fd=fd,der=g@d,lno=v)
    assert abs(val-ref)<1e-9 and abs(fd-g@d)<1e-8
