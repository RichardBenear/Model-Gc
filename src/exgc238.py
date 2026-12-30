"""EX-GC238. Run python src/exgc238.py at repo root."""
from exgc236_controls import geometry
from exgc236 import np, time, json, Path
from scipy.optimize import brentq
from scipy.sparse import csr_matrix
import networkx as nx
OUT=Path(__file__).resolve().parents[1]/"results/EX-GC238"
OUT.mkdir(exist_ok=True)
N=256
labels=['aligned','single','phase','density']

class Model:
    def __init__(self,s):
        X,L,self.eps=geometry(N,s,4)
        A=L.toarray()<0
        self.A=A
        i,j=np.where(np.triu(A))
        self.i,self.j=i,j
        self.m=m=len(i)
        self.d=2*m/N
        self.a=a=int(np.linalg.norm(X-2,axis=1).argmin())
        self.b=b=int(np.argmin(np.where(A[a],np.linalg.norm(X-X[a],axis=1),np.inf)))
        self.inc=(i==a)|(j==a)
        self.ab=self.inc&((i==b)|(j==b))
        B=csr_matrix((np.tile([1.,-1.],m),(np.repeat(np.arange(m),2),np.stack([i,j],1).ravel())),shape=(m,N))
        self.B=B
        self.C=abs(B)
        self.inv=np.linalg.inv((self.C.T@self.C).toarray())
        assert np.allclose((B.T@B).toarray()/self.d,L.toarray())
        self.initial=np.zeros((N+2*m,4),complex)
        z=self.initial[:N]
        z[:]=1
        z[a,1]=np.exp(1j)
        self.target=self.energy(self.initial,1)[1]
        def residual(t,k):
            z[[a,b],k]=np.exp(1j*np.array([t,-t])) if k==2 else np.sqrt([1+t,1-t])
            return self.energy(self.initial,1)[k]-self.target
        self.params=[brentq(residual,0,1,args=(k,),xtol=1e-14) for k in [2,3]]
        for k in (2,3):
            assert abs(residual(self.params[k-2],k))<1e-11
        assert np.max(abs((abs(z)**2).sum(0)-N))<1e-10

    def split(self,y):
        return y[:N],y[N:N+self.m].real,y[N+self.m:].real

    def energy(self,y,K):
        z,q,p=self.split(y)
        r=abs(z)**2-1
        return ((1+q)*abs(self.B@z)**2).sum(0)/self.d+self.eps@r+4*(r*r).sum(0)+.5*(p*p+K*q*q).sum(0)

    def proj(self,F,mode):
        if mode=='local':
            return F-self.C@(self.inv@(self.C.T@F))
        if mode=='total':
            return F-F.mean(0)
        return np.zeros_like(F)

    def rhs(self,y,K,mode):
        z,q,p=self.split(y)
        grad=self.B@z
        out=np.empty_like(y)
        out[:N]=-1j*((self.B.T@((1+q)*grad))/self.d+(self.eps[:,None]+8*(abs(z)**2-1))*z)
        out[N:N+self.m]=p
        out[N+self.m:]=-K*q-self.proj(abs(grad)**2/self.d,mode)
        return out

    def switches(self):
        # Count each unordered old pair once. Three-edge connectivity
        # guarantees that deleting either pair leaves a connected graph.
        assert nx.is_k_edge_connected(nx.from_numpy_array(self.A),3)
        i,j,a,b=self.i,self.j,self.a,self.b
        changed=np.flatnonzero(self.inc|(i==b)|(j==b))
        u,v=np.unique(np.sort(np.array(np.meshgrid(changed,np.arange(self.m))).reshape(2,-1).T,1),axis=0).T
        l,r=i[u],j[u]
        x,y=i[v],j[v]
        ok=(l!=x)&(l!=y)&(r!=x)&(r!=y)
        z=self.initial[:N]
        results=[]
        for x1,y1 in ((x,y),(y,x)):
            mask=ok&~self.A[l,x1]&~self.A[r,y1]
            def bond(s,t):
                return abs(z[s[mask]]-z[t[mask]])**2
            gain=(bond(l,r)+bond(x1,y1)-bond(l,x1)-bond(r,y1))/self.d
            removes=self.ab[u[mask]]|self.ab[v[mask]]
            assert np.max(abs(gain[:,1]))<1e-12
            assert np.all((gain[:,2:]>1e-12)==removes[:,None])
            results.append(gain)
        g=np.concatenate(results)
        return dict(total=len(g),lower=(g>1e-12).sum(0).tolist(),higher=(g< -1e-12).sum(0).tolist(),best=g.max(0).tolist())

    def solve(self,K,mode,h,reverse=False):
        y=self.initial.copy()
        e=self.energy(y,K)
        def advance(y,h):
            f=lambda u:self.rhs(u,K,mode)
            a=f(y)
            b=f(y+h*.5*a)
            c=f(y+h*.5*b)
            d=f(y+h*c)
            return y+h/6*(a+2*b+2*c+d)
        rows=[]
        err=np.zeros(3)
        minimum=1.
        for k in range(round(3/h)+1):
            if k:
                y=advance(y,h)
            z,q,p=self.split(y)
            minimum=min(minimum,float(1+q.min()))
            constraint=self.C.T@q if mode=='local' else q.sum(0)
            err=np.maximum(err,[abs(self.energy(y,K)-e).max(),abs((abs(z)**2).sum(0)-N).max(),abs(constraint).max()])
            if k in [0,round(.35/h),round(1.5/h),round(3/h)]:
                diff=q-q[:,:1]
                force=self.split(self.rhs(y,K,mode))[2]
                rows.append(dict(t=k*h,peak=abs(diff).max(0).tolist(),rms=np.sqrt((diff**2).mean(0)).tolist(),
                  ab=diff[self.ab][0].tolist(),force=abs(force-force[:,:1]).max(0).tolist(),
                  probe=np.sqrt((diff[self.inc]**2).mean(0)).tolist(),
                  linkEnergy=(.5*(p*p+K*q*q).sum(0)).tolist(),
                  fieldVsControl=np.linalg.norm(z-z[:,:1],axis=0).tolist()))
        assert minimum>0
        out=dict(mode=mode,K=K,h=h,rows=rows,minimum=minimum,errors=err.tolist())
        if reverse:
            for _ in range(round(3/h)):
                y=advance(y,-h)
            out['reversal']=float(abs(y-self.initial).max())
        return out

def run(s):
    m=Model(s)
    rec=dict(seed=s,a=m.a,b=m.b,edges=m.m,target=m.target,matched=m.params,switch=m.switches(),runs=[])
    for mode in ['frozen','total','local']:
        for K in ([1,.25,4] if mode!='frozen' else [1]):
            rec['runs'].append(m.solve(K,mode,.01,s==0 and K==1))
            if s==0 and K==1:
                rec['runs'].append(m.solve(K,mode,.005))
    print(s,m.target,rec['switch']['lower'],flush=True)
    return rec

if __name__=='__main__':
    start=time.process_time()
    rows=[run(s) for s in range(8)]
    (OUT/'scores.json').write_text(json.dumps(dict(labels=labels,graphs=rows),indent=2,allow_nan=False)+'\n')
    print('CPU seconds',time.process_time()-start)
