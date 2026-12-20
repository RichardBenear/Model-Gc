"""GC159 P2c. Run from results directory with one argument (probe1, probe2, probe3 for diagnostic).
A local copy of each L8_R_sNNN.json may be used if identical to the archived record."""
import exgc159p2b_pilot as P
from exgc159p2b_pilot import T,M,F,D2,R,E,RX,mark,straight
import time,sys,json,platform
from pathlib import Path
import numpy as np

def run(key):
    seed=int(key) if key.isdigit() else 0
    delta=dict(half=.0005,base=.001,double=.002).get(key,.001)
    reps=3 if key=='base' or key.startswith('probe') else 1
    skip=3*int(key[-1]) if key.startswith('probe') else 0
    tags=['corrected'] if seed else ['original','corrected']
    path=Path('L8_R_s%03d.json'%seed)
    if not path.exists(): path=M.ROOT/'results/EX-GC151/records'/path
    ref=json.loads(path.read_text())['out']
    L=8
    mets=M.mets(L); flat=mets['cos1'](0.)
    rng=np.random.default_rng(int(np.random.SeedSequence([20261216,151,L,seed]).generate_state(1)[0]))
    X=rng.random((rng.poisson(L**4),4))*L
    assert len(X)==ref['N'] and seed==ref['s']
    Xf=T.relax(X,L,flat)
    F.N.logmap=straight
    mark(key+' flat')
    cb=F.Combi(Xf,flat,L)
    mark(key+' stars')
    g0=F.Geo(cb,Xf,flat,risky=np.zeros(cb.N,bool))
    col=D2.colours(g0,1); nc=int(col.max()+1)
    K0=[g0.operator(m) for m,c in R.PV]
    sol=[R.Solver(K) for K in K0]
    res=dict(seed=seed,delta=delta,N=len(X),nc=nc,reference_incomplete=int(cb.incomplete+g0.incomplete),
             archive=ref['ch']['uni']['Pi'],probes=[],geometry={},passed=False)
    del g0
    assert not res['reference_incomplete']
    builds={}
    for tag in tags:
        gs=[]
        for e in (delta,-delta):
            met=mets['uni'](e)
            pts=RX.aligned(T.relax(X,L,met,old=tag=='original'),Xf,L)
            gs.append(F.Geo(cb,pts,met))
            mark(key+' '+tag+' '+str(e))
        builds[tag]=gs
        res['geometry'][tag]=dict(risky=[int(g.nrisky) for g in gs],incomplete=[int(g.incomplete) for g in gs])
        assert not any(res['geometry'][tag]['incomplete'])
    del gs,cb
    for r in range(reps):
        pseed=E.seed(L,seed)+1+159000*(r+skip)
        prng=np.random.default_rng(pseed)
        Z=np.zeros((4*len(X),4*nc),complex)
        ph=np.exp(.5j*np.pi*prng.integers(0,4,len(X)))
        for j in range(4): Z[4*np.arange(len(X))+j,4*col+j]=ph
        result=dict(phase_seed=int(pseed))
        for tag in tags: result[tag]=dict(flav=[],contact=[],pair=[])
        for i,(m,c) in enumerate(R.PV):
            y=sol[i].solve(Z,H=True)
            for tag in tags:
                kp,km=[g.operator(m) for g in builds[tag]]
                k1=(kp-km)/(2*delta); k2=(kp+km-2*K0[i])/delta**2
                x=sol[i].solve(np.asarray(k1@Z))
                a=np.sum(y.conj()*np.asarray(k2@Z)); b=np.sum(y.conj()*np.asarray(k1@x))
                result[tag]['flav'].append(float((a-b).real))
                result[tag]['contact'].append(float(a.real))
                result[tag]['pair'].append(float(-b.real))
                del x,kp,km,k1,k2
            del y
            mark(key+' probe %d mass %.2f'%(r,m))
        for tag in tags:
            for k in ('flav','contact','pair'):
                result[tag]['Pi' if k=='flav' else k+'_sum']=float(sum(c*v for v,(m,c) in zip(result[tag][k],R.PV)))
        result['difference']=result['corrected']['Pi']-(res['archive'] if seed else result['original']['Pi'])
        res['probes'].append(result)
        print(key,r,result['difference'],flush=True)
        if key=='base' and r==0:
            assert abs(result['original']['Pi']-res['archive'])<1.e-4
            assert abs(result['corrected']['Pi']+2.235266341944701)<1.e-4
        res['passed']=r==reps-1
        T.save('sensitivity_'+key,res)
if __name__=='__main__': run(sys.argv[1])
