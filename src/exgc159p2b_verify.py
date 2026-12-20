"""GC159 P2b supplemental check against the GC139 connection and shooting code."""
import exgc159p2b as T
import exgc139 as G
import exgc147_dev4 as D4
import numpy as np

def check():
    rng=np.random.default_rng(159002)
    X=8*rng.random((64,4))
    d=rng.normal(size=(64,4))
    d*=rng.uniform(.2,1.14,size=(64,1))/np.linalg.norm(d,axis=1)[:,None]
    rows=[]
    for n in (1,2):
        for e in (.001,-.001):
            for phase in ('cos','sin'):
                met=T.B.Metric('tt1',eps=e,n=n,L=8) if phase=='cos' else D4.Shifted(e,n,8)
                tab=G.GammaTable(met,8)
                v,res,ok=G.logmap(tab,X,X+d,ns=48)
                assert ok.all()
                x=X.copy()
                if phase=='sin': x[:,2]-=8/(4*n)
                u=T.flow(3,x,d,e,met.k,16,True)
                end,_,_=G.integrate(tab,X,u,48)
                f=T.flow(3,x,v,e,met.k,16,False)
                err=lambda y:float(np.linalg.norm(y,axis=1).max())
                rows.append(dict(n=n,eps=e,phase=phase,velocity=err(u-v),
                                 reference_endpoint=err(end-X-d),new_endpoint=err(f-d),shoot=res))
                T.guard()
    return dict(passed=bool(len(rows)==8),rows=rows,criterion='All reference shots converged. Differences descriptive.')
if __name__=='__main__': T.save('independent_tt1',check())
