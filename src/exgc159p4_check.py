"""P4 post hoc validation. Execute separately after the primary run in its output directory."""
import exgc159p4 as P
from exgc159p4 import F,N,R,A,PV,np,time,Path,json
from exgc159p4_score import calc
from collections import Counter
def run():
    L=4; n=8; h=.001
    base=json.loads(Path('L4_s0.json').read_text())
    rng=np.random.default_rng(int(np.random.SeedSequence([20261220,159,4,L,0]).generate_state(1)[0]))
    X=rng.random((rng.poisson(L**4),4))*L
    validation=P.verify(L,X)
    met=P.Slabs(L,(0.,0.,0.))
    Xf=P.relax(X,L,met,n)
    def logmap(G,a,b,ns):
        return P.move(a,b-a,met,ns,True),0.,np.ones(len(a),bool)
    N.logmap=logmap
    cb=F.Combi(Xf,met,L,ns=2*n)
    star_full=F.star_full
    def track(Y,d):
        i=len(visits)
        visits.append(i)
        ans=star_full(Y,d)
        sel,S=ans[:2]
        for a in np.unique(S[S!=0]):
            z=cb.c_start[i]+sel[a-1]
            j=int(cb.c_j[z]); o=cb.c_o[z]
            counts[(i,j,tuple(o)) if i<j else (j,i,tuple(-o))]+=1
        return ans
    F.star_full=track
    out={tag:dict(L=4,seed=0,job=0,h=h,n=n,N=len(X),PV=PV,check=validation,cases={}) for tag in ('full','fixed_volume','drop_single')}
    for key in base['cases']:
        visits=[]; counts=Counter()
        met=P.Slabs(4,tuple({'+':h,'-':-h,'0':0.}[k] for k in key))
        pts=Xf if key=='000' else R.aligned(P.relax(X,L,met,n),Xf,L)
        g=F.Geo(cb,pts,met,risky=np.ones(len(X),bool))
        assert len(visits)==len(X) and not g.incomplete
        single=np.array([counts[k]==1 for k in g.keys])
        assert sum(single)==g.onesided
        V=g.V.copy()
        for tag in out:
            g.V=V.copy()
            if tag=='fixed_volume': g.V*=L**4/g.V.sum()
            if tag=='drop_single':
                dv=g.star[single]*g.l[single]/8
                np.add.at(g.V,g.i[single],-dv); np.add.at(g.V,g.j[single],-dv)
                g.star[single]=0.
            vals=[A.logdet_dense(g.operator(m)) for m,_ in PV]
            out[tag]['cases'][key]=dict(log=vals,volume=float(g.V.sum()),one=int(g.onesided))
        if key in ('000','00-','--0','-0-','0--'): print(key,time.process_time()-P.start,flush=True)
        Path('mesh_partial.json').write_text(json.dumps(out))
        if time.process_time()-P.start>1200: raise RuntimeError('control CPU stop')
    result=dict(primary=calc(base),results={k:calc(r) for k,r in out.items()},records=out,cpu_s=time.process_time()-P.start)
    Path('checks.json').write_text(json.dumps(result,indent=1))
if __name__=='__main__': run()
