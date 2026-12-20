"""GC159-P2d corrected uniform shear study. Run from an empty output directory.
python path/to/src/exgc159p2d.py run   (needs psutil)
Each worker uses the GC159 P2b constant metric path and P2c trace estimator.
"""
import os,sys,json,time
from pathlib import Path
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMBA_NUM_THREADS'):
    os.environ[k]='1'
jobs=[(8,1),(8,2),(8,3),(4,0),(5,0),(6,0),(4,1),(5,1),(6,1),(4,2),(5,2),(6,2),
      (8,4),(8,5)]+[(l,i) for i in range(3,6) for l in (4,5,6)]

def run():
    import psutil,subprocess
    root=Path(__file__).resolve()
    assert not Path('p2d_ledger.json').exists()
    queue=jobs.copy(); active={}; finished=[]; total=0.
    while queue or active:
        used=total+sum(t for _,t in active.values())
        while queue and len(active)<4 and used<6650:
            l,i=queue.pop(0)
            p=subprocess.Popen([sys.executable,'-u',str(root),str(l),str(i)])
            active[p]=((l,i),0.)
        if not active: break
        time.sleep(2)
        for p,(j,t) in list(active.items()):
            try:
                a=psutil.Process(p.pid).cpu_times()
                t=max(t,a.user+a.system)
            except psutil.NoSuchProcess: pass
            active[p]=(j,t)
            if p.poll() is not None:
                f=Path('L%d_s%d.json'%j)
                t=max(t,json.loads(f.read_text())['cpu_s'] if f.exists() else 0.)+3
                finished.append(dict(job=j,exit=p.returncode,upper_s=t))
                total+=t
                del active[p]
        used=total+sum(t for _,t in active.values())
        if used>=6960:
            for p in active: p.terminate()
            for p in active: p.wait()
            print('CPU stop',used,flush=True)
        Path('p2d_ledger.json').write_text(json.dumps(dict(finished=finished,remaining=queue,active=list(active.values()),charged_s=used),indent=1))
        if used>=6960: break

def worker(L,s):
    t0=time.process_time()
    import exgc159p2b_pilot as P
    from exgc159p2b_pilot import T,M,F,D2,R,E,RX,straight
    import numpy as np
    def mark(msg): print(L,s,msg,round(time.process_time()-t0,2),flush=True)
    delta=.001
    seed=[20261216,151,L,s] if L==8 else [20261220,159,4,L,s]
    rng=np.random.default_rng(int(np.random.SeedSequence(seed).generate_state(1)[0]))
    X=rng.random((rng.poisson(L**4),4))*L
    mets=M.mets(L); flat=mets['cos1'](0.)
    Xf=T.relax(X,L,flat)
    F.N.logmap=straight
    cb=F.Combi(Xf,flat,L)
    mark('stars')
    g0=F.Geo(cb,Xf,flat,risky=np.zeros(cb.N,bool))
    col=D2.colours(g0,1); nc=int(col.max()+1)
    K0=[g0.operator(m) for m,c in R.PV]
    sol=[R.Solver(K) for K in K0]
    def qc(g):
        return dict(incomplete=int(g.incomplete),onesided=int(g.onesided),risky=int(g.nrisky),
                    volume=float(g.V.sum()),minV=float(g.V.min()))
    res=dict(seed=s,seed_input=seed,L=L,N=len(X),nc=nc,delta=delta,base_incomplete=int(cb.incomplete),
             geometry=[qc(g0)],probes=[],passed=False)
    del g0
    gs=[]
    for e in (delta,-delta):
        met=mets['uni'](e)
        pts=RX.aligned(T.relax(X,L,met),Xf,L)
        gs.append(F.Geo(cb,pts,met))
        res['geometry'].append(qc(gs[-1]))
    del cb
    mark('geometry')
    assert not res['base_incomplete'] and all(not g['incomplete'] and g['minV']>0 for g in res['geometry'])
    for r in range(3):
        pseed=E.seed(L,s)+1+159000*r
        prng=np.random.default_rng(pseed)
        Z=np.zeros((4*len(X),4*nc),complex)
        ph=np.exp(.5j*np.pi*prng.integers(0,4,len(X)))
        for j in range(4): Z[4*np.arange(len(X))+j,4*col+j]=ph
        a=[]; b=[]
        for i,(m,c) in enumerate(R.PV):
            y=sol[i].solve(Z,H=True)
            kp,km=[g.operator(m) for g in gs]
            k1=(kp-km)/(2*delta); k2=(kp+km-2*K0[i])/delta**2
            x=sol[i].solve(np.asarray(k1@Z))
            a.append(float(np.sum(y.conj()*np.asarray(k2@Z)).real))
            b.append(float(-np.sum(y.conj()*np.asarray(k1@x)).real))
            del y,x,kp,km,k1,k2
        pi=float(sum(c*(v+w) for v,w,(m,c) in zip(a,b,R.PV)))
        assert np.isfinite(pi)
        res['probes'].append(dict(phase_seed=int(pseed),contact=a,pair=b,Pi=pi))
        mark('probe %d %.7f'%(r,pi))
        res.update(passed=r==2,cpu_s=time.process_time()-t0)
        Path('L%d_s%d.json'%(L,s)).write_text(json.dumps(res,indent=1))
if __name__=='__main__':
    if sys.argv[1]=='run': run()
    else: worker(int(sys.argv[1]),int(sys.argv[2]))
