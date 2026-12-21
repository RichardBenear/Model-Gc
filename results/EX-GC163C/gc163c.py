"""Run from EX-GC163C with repository paths or explicit src, A, P2d folders."""
import os,sys,json,time,platform
from pathlib import Path
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[k]='1'
start=time.process_time()
src,adir,pdir=map(Path,sys.argv[1:] or ['../../src','../EX-GC163A','../EX-GC159/P2d'])
sys.path[:0]=[str(src.resolve()),str(adir.resolve())]
import numpy as np, scipy
from exgc159p2b_pilot import T,M,F,R,straight
import gc163a as A
F.N.logmap=straight
ref={r['seed']:r for r in json.loads((pdir/'records.json').read_text()) if r['L']==4}

def prepare(s):
    r=ref[s]
    rng=np.random.default_rng(int(np.random.SeedSequence(r['seed_input']).generate_state(1)[0]))
    x=rng.random((rng.poisson(256),4))*4
    assert len(x)==r['N']
    flat=M.mets(4)['cos1'](0.)
    xf=T.relax(x,4,flat)
    cb=F.Combi(xf,flat,4)
    assert not cb.incomplete
    g=F.Geo(cb,xf,flat,risky=np.zeros(len(x),bool))
    return xf,cb,g

def calculate(s,h,xf,cb,g):
    gs=[g]+[F.Geo(cb,xf,M.mets(4)['uni'](e)) for e in (h,-h)]
    for a in gs:
        assert not a.incomplete and not a.onesided and a.V.min()>0
    out=dict(seed=s,N=len(xf),h=h,volume_error=max(abs(a.V.sum()/256-1) for a in gs),
             minV_error=abs(g.V.min()-ref[s]['geometry'][0]['minV']))
    assert out['volume_error']<1e-7 and out['minV_error']<1e-7
    for sign,key in [(1,'pos'),(-1,'neg')]:
        detail=[]; fd=0.
        for mass,c in R.PV:
            a,b,d=[geo.operator(sign*mass) for geo in gs]
            inv=np.linalg.inv(a.toarray())
            k1=(b-d)/(2*h)
            k2=(b+d-2*a)/h**2
            B=(k1.T@inv.T).T
            # Only diagonal of inv @ k2 enters the trace.
            coo=k2.tocoo()
            contact=np.dot(inv[coo.col,coo.row],coo.data)
            val=(contact-np.einsum('ij,ji->',B,B)).real
            detail.append(float(val))
            if s==0:
                l0,lp,lm=[np.linalg.slogdet(k.toarray())[1] for k in (a,b,d)]
                fd+=c*((lp-l0)+(lm-l0))/h**2
            del inv,B
        out[key]=dict(total=sum(c*v for (_,c),v in zip(R.PV,detail)),flavours=detail)
        if s==0: out[key]['direct']=fd
    out['even']=(out['pos']['total']+out['neg']['total'])/2
    out['odd']=(out['pos']['total']-out['neg']['total'])/2
    A.start=time.process_time()
    shapes=[A.geometry(xf,e,0) for e in (0,h,-h)]
    out['cross_error']=max(abs(a.V-b['V']).max() for a,b in zip(gs,shapes))
    assert out['cross_error']<1e-7
    base,p,m=shapes
    D=(p['S']-m['S'])/(2*h)
    out['rms']=np.sqrt(np.mean((D*D).sum((1,2))))
    out['changed']=np.mean([not (i==j==k) for i,j,k in zip(base['links'],p['links'],m['links'])])
    return out

if __name__=='__main__':
    data=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,rows=[])
    for s in range(6):
        if time.process_time()-start>=450: raise SystemExit('stop')
        state=prepare(s)
        for h in ([.001,.0005] if s==0 else [.001]):
            if time.process_time()-start>=450: raise SystemExit('stop')
            r=calculate(s,h,*state)
            data['rows'].append(r)
            data['cpu_s']=time.process_time()-start
            Path('records.json').write_text(json.dumps(data,indent=1,allow_nan=False)+'\n')
            print(s,h,r['even'],r['rms'],data['cpu_s'],flush=True)
