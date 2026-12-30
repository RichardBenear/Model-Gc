"""EX-GC238. Independent exchange path calculation using signed rank-one Laplacians."""
from exgc238 import OUT, geometry, np, json, time
from scipy.integrate import solve_ivp
from scipy.sparse import csr_matrix

def test(r):
    n=256
    X,L,eps=geometry(n,r['seed'],4)
    a,b=r['a'],r['b']
    A=L.toarray()<0
    d=A.sum()/n
    c,e=np.where(A)
    ok=(c!=a)&(c!=b)&(e!=a)&(e!=b)&~A[a,c]&~A[b,e]
    c,e=c[ok],e[ok]
    length=np.linalg.norm(X[a]-X[c],axis=1)+np.linalg.norm(X[b]-X[e],axis=1)
    assert len(c)==r['switch']['lower'][2]==r['switch']['lower'][3]
    out=[]
    for idx in [length.argmin(),length.argmax()]:
        u,v=int(c[idx]),int(e[idx])
        adj=A.copy()
        for i,j in [(a,b),(u,v),(a,u),(b,v)]:
            adj[i,j]=adj[j,i]=not adj[i,j]
        assert np.array_equal(A.sum(1),adj.sum(1))
        M=csr_matrix((A.astype(float)-adj)/d)
        for k in (1,2,3):
            z=np.ones(n,complex)
            t,w=r['matched']
            z[[a,b]]=[np.exp(1j),1] if k==1 else (np.exp(1j*np.array([t,-t])) if k==2 else np.sqrt([1+w,1-w]))
            gain=-np.vdot(z,M@z).real
            assert abs(gain-r['switch']['best'][k])<1e-12
            if k==1:
                continue
            def rhs(time,y):
                f=y[:-2]
                change=M@f
                return np.r_[-1j*(L@f+y[-2]*change+(eps+8*(abs(f)**2-1))*f),
                             y[-1],-np.vdot(f,change).real]
            def back(t,y):return y[-2].real
            def done(t,y):return 1-y[-2].real
            back.direction=done.direction=-1
            back.terminal=done.terminal=True
            sol=solve_ivp(rhs,[0,3],np.r_[z,0,0],method='DOP853',events=[back,done],
                          rtol=1e-10,atol=1e-12,max_step=.01)
            assert sol.success
            f=sol.y[:-2]
            x,p=sol.y[-2:].real
            rho=abs(f)**2-1
            energy=(f.conj()*(L@f+x*(M@f))).real.sum(0)+eps@rho+4*(rho*rho).sum(0)+p*p/2
            assert max(abs(energy-r['target']))<1e-8
            out.append(dict(sites=[a,b,u,v],launch=k,newLength=length[idx],gain=gain,
                            last=sol.t[-1],peak=x.max(),end=x[-1],norm=max(abs(rho.sum(0))),
                            drift=max(abs(energy-r['target']))))
    return out

if __name__=='__main__':
    start=time.process_time()
    g=json.loads((OUT/'scores.json').read_text())['graphs']
    runs=[test(r) for r in g]
    (OUT/'exchange.json').write_text(json.dumps(runs,indent=2,allow_nan=False)+'\n')
    print('CPU seconds',time.process_time()-start)
