"""GC163A. Python 3, NumPy, SciPy. Run in a fresh directory."""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from scipy.spatial import ConvexHull,cKDTree
from scipy.stats import t
import time,json,itertools,scipy
from pathlib import Path

L=4
I=np.eye(4)
rc=1.15
images=np.array(list(itertools.product((-1,0,1),repeat=4)))
start=time.process_time()

def chart(x,axis,inv=False):
    if axis is None: return x
    y=x.copy()
    k=2*np.pi/L
    if inv and axis==2:
        for _ in range(7):
            z=k*y[:,2]
            y[:,2]-=(y[:,2]+.3/k*np.sin(z)-x[:,2])/(1+.3*np.cos(z))
    else:
        y[:,axis]+=(-1 if inv else 1)*.3/k*np.sin(k*x[:,2])
    return y

def generate(x,A,steps,axis):
    # Use exact Cartesian geodesic endpoints and inverse chart at every step.
    u=chart(x,axis,True)
    for step in range(steps+1):
        y=chart(u,axis)
        i,j=cKDTree(y%L,boxsize=L).query_pairs(1.2,output_type='ndarray').T
        dx=y[j]-y[i]
        offset=-np.rint(dx/L).astype(int)
        d=dx+L*offset
        r=np.linalg.norm(d@A.T,axis=1)
        ok=r<rc
        i,j,r,d=i[ok],j[ok],r[ok],d[ok]
        if step==steps:
            return y,set(map(tuple,np.column_stack((i,j,offset[ok]))))
        f=d*(4/rc*(1-r/rc)**3/r)[:,None]
        F=np.zeros_like(y)
        np.add.at(F,i,-f)
        np.add.at(F,j,f)
        u=chart(y+.05*F,axis,True)

def cell(r):
    # Polar dual of r.v <= |r|^2/2. Dual vertices are facet neighbours.
    dual=ConvexHull(2*r/(r*r).sum(1)[:,None])
    h=dual.equations
    assert h[:,4].max()<0
    v=-h[:,:4]/h[:,4:]
    hull=ConvexHull(v)
    # Cone triangulated boundary to generator at local origin.
    b=v[hull.simplices]
    vol=np.abs(np.linalg.det(b))/24
    V=vol.sum()
    w=vol/V
    p=b.sum(1)
    c=w@p/5
    Q=((p.T*w)@p+np.einsum('n,nij,nik->jk',w,b,b))/30-np.outer(c,c)
    assert abs(V/hull.volume-1)<1e-9
    return V,Q,dual.vertices,np.linalg.norm(v,axis=1).max()

def geometry(x,e,steps,axis=None):
    a=np.arcsinh(e)/2
    A=I.copy()
    A[0,0]=A[1,1]=np.cosh(a)
    A[0,1]=A[1,0]=np.sinh(a)
    y,pairs=generate(x,A,steps,axis)
    O=I if axis is None else np.array([[.8,0,.6,0],[0,1,0,0],[-.6,0,.8,0],[0,0,0,1]])
    B=O@A
    n=len(y)
    wraps=np.floor(y/L).astype(int)
    z=y-L*wraps
    tiled=(z[None,:,:]+L*images[:,None,:]).reshape(-1,4)@B.T
    tree=cKDTree(tiled)
    V=[]; Q=[]; links=[]
    for i,pt in enumerate(z@B.T):
        for size in (128,256,512,1024,2048):
            distances,ix=tree.query(pt,k=size+2)
            ids=ix[1:-1]
            v,q,nb,rmax=cell(tiled[ids]-pt)
            if 2*rmax<min(distances[-1],L*np.exp(-abs(a)))-1e-10: break
        else: raise RuntimeError('uncertified halo')
        j=ids[nb]%n
        off=images[ids[nb]//n]+wraps[i]-wraps[j]
        links.append(set(map(tuple,np.column_stack((j,off)))))
        V.append(v); Q.append(O.T@q@O)
    for i,edges in enumerate(links):
        for j,*off in edges:
            assert (i,*[-b for b in off]) in links[j]
    V=np.array(V); Q=np.array(Q)
    S=Q/np.trace(Q,axis1=1,axis2=2)[:,None,None]-I/4
    eig=np.linalg.eigvalsh(S)
    assert eig.min()>-.25
    mismatch=np.array([np.mean([np.sum((S[i]-S[j])**2) for j,*_ in sorted(edges)]) for i,edges in enumerate(links)])
    err=abs(V.sum()/L**4-1)
    assert err<1e-8
    assert time.process_time()-start<300
    return dict(S=S,V=V,links=links,pairs=pairs,err=err,eig=eig,mis=mismatch)

def control(b,g):
    assert g['links']==b['links'] and g['pairs']==b['pairs']
    d=dict(S=float(np.linalg.norm(b['S']-g['S'],axis=(1,2)).max()),
           V=float(abs(g['V']/b['V']-1).max()),eig=float(abs(b['eig']-g['eig']).max()))
    assert max(d.values())<1e-8
    return d

def box():
    lengths=np.array([.75,1.,1.25,1.5])
    v,q,_,_=cell(np.vstack((I,-I))*lengths)
    ref=np.diag(lengths**2)/12
    err=max(abs(v/lengths.prod()-1),np.linalg.norm(q-ref)/np.linalg.norm(ref))
    assert err<1e-9
    return float(err)

def measure(x,b,e,steps):
    m,p=[geometry(x,z,steps) for z in (-e,e)]
    D=(p['S']-m['S'])/(2*e)
    d2=(D**2).sum((1,2))
    same=np.array([u==v==w for u,v,w in zip(m['links'],b['links'],p['links'])])
    def rms(a):
        return float(np.sqrt(a.mean())) if len(a) else None
    return dict(rms=rms(d2),stable=rms(d2[same]),changed=rms(d2[~same]),
                changed_fraction=float(1-same.mean()),signed01=float(D[:,0,1].mean()),
                force_pair_delta=len(m['pairs']^p['pairs']),
                edge_delta=sum(len(u^v) for u,v in zip(m['links'],p['links']))//2,
                mismatch_rms=rms(((p['mis']-m['mis'])/(2*e))**2),
                volume_err=max(g['err'] for g in (b,m,p)),
                base_mismatch=float(b['mis'].mean()),
                median_min_gap=float(np.median(np.diff(b['eig'],axis=1).min(axis=1))))

def stats(rows):
    out={}
    for k in rows[0]['fixed']:
        a,b=[np.array([r[mode][k] for r in rows],float) for mode in ('fixed','relaxed')]
        out[k]={}
        for name,v in [('fixed',a),('relaxed',b),('difference',b-a)]:
            if np.isfinite(v).all():
                h=t.ppf(.975,5)*v.std(ddof=1)/np.sqrt(6)
                out[k][name]=[v.mean(),v.mean()-h,v.mean()+h]
    return out

def run():
    out=dict(numpy=np.__version__,scipy=scipy.__version__,box=box(),controls={},half={},rows=[])
    for s in range(6):
        rng=np.random.default_rng(int(np.random.SeedSequence([20261220,159,4,L,s]).generate_state(1)[0]))
        x=rng.random((rng.poisson(L**4),4))*L
        row=dict(seed=s,N=len(x))
        for mode,steps in [('fixed',0),('relaxed',150)]:
            b=geometry(x,0,steps)
            if s==0:
                for axis in (0,2):
                    out['controls'][mode+str(axis)]=control(b,geometry(x,0,steps,axis))
                out['half'][mode]=measure(x,b,.0005,steps)
            row[mode]=measure(x,b,.001,steps)
            print(s,mode,row[mode]['rms'],round(time.process_time()-start,2),flush=True)
        out['rows'].append(row)
    floor=100*max(d['S'] for d in out['controls'].values())/.001
    out['floor']=floor
    out['half_shift']={m:abs(out['half'][m]['rms']/out['rows'][0][m]['rms']-1) for m in out['half']}
    out['resolved']=all(r[m][k]>floor for r in out['rows'] for m in out['half'] for k in ('rms','stable')) and max(out['half_shift'].values())<.05
    out['stats']=stats(out['rows'])
    out['cpu_seconds']=time.process_time()-start
    Path('results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')

if __name__=='__main__':
    run()
