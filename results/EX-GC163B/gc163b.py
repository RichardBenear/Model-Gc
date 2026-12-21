"""Run in results/EX-GC163B. Optional args: source dir, GC163A dir, P2d dir."""
import os,sys,time,json,platform
from pathlib import Path
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[k]='1'
start=time.process_time()
src,adir,pdir=map(Path,sys.argv[1:] or ['../../src','../EX-GC163A','../EX-GC159/P2d'])
sys.path[:0]=[str(src.resolve()),str(adir.resolve())]
import numpy as np, scipy
from scipy.stats import spearmanr
from exgc159p2b_pilot import T,M,F,D2,R,E,RX,straight
import gc163a as A
F.N.logmap=straight
ref={r['seed']:r for r in json.loads((pdir/'records.json').read_text()) if r['L']==4}
prev=json.loads((adir/'results.json').read_text())['rows']

def shapes(x,steps,h):
    A.start=time.process_time()
    b,p,m=[A.geometry(x,e,steps) for e in (0,h,-h)]
    stable=np.array([u==v==w for u,v,w in zip(b['links'],p['links'],m['links'])])
    return np.linalg.norm((p['S']-m['S'])/(2*h),axis=(1,2)),stable,[g['V'] for g in (b,p,m)]

def arm(s,mode,h):
    rec=ref[s]
    rng=np.random.default_rng(int(np.random.SeedSequence(rec['seed_input']).generate_state(1)[0]))
    x=rng.random((rng.poisson(256),4))*4
    n=len(x)
    assert n==rec['N']
    steps=150 if mode=='relaxed' else 0
    mets=M.mets(4)
    flat=mets['cos1'](0.)
    xf=T.relax(x,4,flat) if steps else x
    cb=F.Combi(xf,flat,4)
    gs=[F.Geo(cb,xf,flat,risky=np.zeros(n,bool))]
    for e in (h,-h):
        met=mets['uni'](e)
        pts=RX.aligned(T.relax(x,4,met),xf,4) if steps else x
        gs.append(F.Geo(cb,pts,met))
    assert not cb.incomplete
    for g in gs:
        assert not g.incomplete and not g.onesided and g.V.min()>0 and abs(g.V.sum()/256-1)<1e-7
    out=dict(seed=s,mode=mode,h=h,N=n,vol_err=max(abs(g.V.sum()/256-1) for g in gs))
    col=D2.colours(gs[0],1)
    nc=col.max()+1
    Z=np.zeros((4*n,3,4*nc),complex)
    for r,probe in enumerate(rec['probes']):
        ph=np.exp(.5j*np.pi*np.random.default_rng(probe['phase_seed']).integers(0,4,n))
        for j in range(4): Z[4*np.arange(n)+j,r,4*col+j]=ph
    Z=Z.reshape(4*n,-1)
    sites=[]
    for sign,key in [(1,'pos'),(-1,'neg')]:
        site=np.zeros(n); probes=np.zeros(3); fd=0.; detail=[]
        for mass,c in R.PV:
            a,b,d=[g.operator(sign*mass) for g in gs]
            inv=np.linalg.inv(a.toarray())
            k1=(b-d)/(2*h)
            k2=(b+d-2*a)/h**2
            B=(k1.T@inv.T).T
            C=(k2.T@inv.T).T
            diag=C.diagonal()-np.einsum('ij,ji->i',B,B)
            term=diag.real.reshape(n,4).sum(1)
            site+=c*term
            z=(Z.conj()*(C@Z-B@(B@Z))).real.reshape(4*n,3,-1).sum((0,2))
            probes+=c*z
            detail.append(float(term.sum()))
            if s==0:
                l0,lp,lm=[np.linalg.slogdet(K.toarray())[1] for K in (a,b,d)]
                fd+=c*((lp-l0)+(lm-l0))/h**2
            del inv,B,C
        out[key]=dict(total=site.sum(),probes=probes.tolist(),flavours=detail)
        if s==0: out[key]['direct']=fd
        sites.append(site)
    even=(sites[0]+sites[1])/2
    out['even']=even.sum()
    out['odd']=(sites[0]-sites[1]).sum()/2
    if h==.001:
        if steps:
            out['probe_err']=max(abs(v-w['Pi']) for v,w in zip(out['pos']['probes'],rec['probes']))
        shape,stable,vol=shapes(x,steps,h)
        old=prev[s][mode]
        out.update(rms=np.sqrt(np.mean(shape**2)),changed=1-stable.mean(),
                   vol_cross=max(np.max(abs(g.V-v)) for g,v in zip(gs,vol)),
                   rho=spearmanr(shape,abs(even)).statistic,
                   rho_stable=spearmanr(shape[stable],abs(even[stable])).statistic,
                   share=abs(even[~stable]).sum()/abs(even).sum())
        out['shape_err']=max(abs(out['rms']-old['rms']),abs(out['changed']-old['changed_fraction']))
    return out

if __name__=='__main__':
    data=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,rows=[])
    for s in range(6):
        for h in ([.001,.0005] if s==0 else [.001]):
            for mode in ('fixed','relaxed'):
                if time.process_time()-start>=600: raise SystemExit('stop')
                row=arm(s,mode,h)
                data['rows'].append(row)
                data['cpu_s']=time.process_time()-start
                Path('records.json').write_text(json.dumps(data,allow_nan=False)+'\n')
                print(s,h,mode,row['even'],row.get('probe_err'),data['cpu_s'],flush=True)
