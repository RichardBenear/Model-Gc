"""Standalone GC159-P2b L8 matched uniform-only pilot. Run after exgc159p2b.py."""
import exgc159p2b as T
import exgc151_run as M
import exgc147 as F, exgc147_dev2 as D2, exgc147_run as R, exgc148_run as E, exgc151 as RX
import time,sys,json
from pathlib import Path
import numpy as np

def mark(label):
    print(label,round(time.process_time()-T.start,2),flush=True)
    T.guard()

# Only for constant metrics. Avoid repeated shooting with zero connection.
def straight(G,X,Y,ns):
    assert not G.comps
    return Y-X,0.,np.ones(len(X),bool)

def run():
    with open('numerical_check.json') as f: assert json.load(f)['passed']
    archive=Path(sys.argv[1]) if len(sys.argv)>1 else M.ROOT/'results/EX-GC151/records/L8_R_s000.json'
    with open(archive) as f: ref=json.load(f)['out']
    L,s=8,0
    mets=M.mets(L); flat=mets['cos1'](0.); delta=R.DL
    rng=np.random.default_rng(int(np.random.SeedSequence([20261216,151,L,s]).generate_state(1)[0]))
    X=rng.random((rng.poisson(L**4),4))*L
    assert len(X)==ref['N']==4136
    Xf=T.relax(X,L,flat)
    mark('flat points')
    F.N.logmap=straight
    cb=F.Combi(Xf,flat,L)
    mark('reference stars')
    g0=F.Geo(cb,Xf,flat,risky=np.zeros(cb.N,bool))
    col=D2.colours(g0,1); nc=int(col.max()+1)
    prng=np.random.default_rng(E.seed(L,s)+1)
    Z=np.zeros((4*cb.N,4*nc),complex)
    ph=np.exp(.5j*np.pi*prng.integers(0,4,cb.N))
    for j in range(4): Z[4*np.arange(cb.N)+j,4*col+j]=ph
    K0=[g0.operator(m) for m,c in R.PV]
    sol=[R.Solver(K) for K in K0]
    y=[]
    for sv in sol:
        y.append(sv.solve(Z,H=True)); sv.KH=None
        mark('adjoint')
    del g0
    res=dict(N=len(X),L=L,seed=s,nc=nc,incomplete=int(cb.incomplete),delta=delta,
             spectrum=R.PV,archive=ref['ch']['uni'],passed=False)
    prev=[]
    for tag in ('original','corrected'):
        geos=[]; errors=[]
        for j,e in enumerate((delta,-delta)):
            met=mets['uni'](e)
            pts=RX.aligned(T.relax(X,L,met,old=tag=='original'),Xf,L)
            if tag=='original': prev.append(pts)
            else: errors.append(float(T.A.norm(pts-prev[j]).max()))
            geos.append(F.Geo(cb,pts,met))
            mark(tag+' geometry')
        vals=[]
        for i,(m,c) in enumerate(R.PV):
            kp,km=[g.operator(m) for g in geos]
            k1=(kp-km)/(2*delta); k2=(kp+km-2*K0[i])/delta**2
            x=sol[i].solve(np.asarray(k1@Z))
            vals.append(float(np.real(np.sum(y[i].conj()*np.asarray(k2@Z))-np.sum(y[i].conj()*np.asarray(k1@x)))))
            mark(tag+' '+str(m))
        res[tag]=dict(flav=vals,Pi=float(sum(c*v for v,(m,c) in zip(vals,R.PV))),
                      nrisky=[g.nrisky for g in geos],incomplete=[int(g.incomplete) for g in geos],max_move=errors)
        del geos
        if tag=='original':
            res['archive_abs_error']=abs(res[tag]['Pi']-res['archive']['Pi'])
            T.save('pilot_checkpoint',res)
            if res['archive_abs_error']>=1e-4: return res
    res['difference']=res['corrected']['Pi']-res['original']['Pi']
    res['passed']=not (cb.incomplete or any(res['original']['incomplete']+res['corrected']['incomplete']))
    return res
if __name__=='__main__': T.save('matched_uniform',run())
