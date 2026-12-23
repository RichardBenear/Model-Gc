"""EX-GC174U: conditional positive harmonic bosonic holonomy selection.
Usage: python src/exgc174u.py [output.json]
Tiny desk controls; no physical gravity calculation.
"""
import os
for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
import json, time, platform, sys, math
from pathlib import Path
from collections import defaultdict
import numpy as np
import scipy
from scipy.spatial import Delaunay
from exgc174t import Q, ID, PERMS, shared, faces, rankperm, inv, edges_of, directed, group_and_tree, cost
ROOT=Path(__file__).resolve().parents[1]
SEED=17420261224
SWAP=np.array([1,0,2,3,4])
def matrix(p):
    return Q.T@np.eye(5)[:,p]@Q

def H(n,edges,weights,inertias,ps):
    B=np.zeros((4*n,4*n))
    for (u,v),w,p in zip(edges,weights,ps):
        a=slice(4*u,4*u+4); b=slice(4*v,4*v+4)
        R=matrix(p)
        B[a,a]+=w*np.eye(4); B[b,b]+=w*np.eye(4)
        B[b,a]-=w*R; B[a,b]-=w*R.T
    D=np.repeat(np.sqrt(inertias),4)
    return B/D[:,None]/D[None,:]
def spec(A):
    eig=np.linalg.eigvalsh(A); scale=max(1.,float(np.max(abs(eig))))
    tol=1e-11*scale
    if min(eig)<-tol: raise ValueError('not PSD')
    nzero=int(sum(abs(eig)<=tol))
    eig[abs(eig)<=tol]=0.
    return eig,nzero
def e0(e):return float(.5*np.sqrt(e).sum())
def ctype(p):
    unseen=set(range(5)); sizes=[]
    while unseen:
        i=min(unseen); n=0
        while i in unseen: unseen.remove(i);i=int(p[i]);n+=1
        sizes.append(n)
    return '+'.join(str(i) for i in sorted(sizes,reverse=True))
def ring(n,p):
    links=[(i,i+1) for i in range(n-1)]+[(0,n-1)]
    return H(n,links,np.ones(n),np.ones(n),[ID]*(n-1)+[p])
def triangles():
    flat,_=spec(ring(3,ID)); out=defaultdict(list); times=[.05,.5,2,8]
    for p in PERMS:
        e,z=spec(ring(3,p)); diff=e0(e)-e0(flat)
        gaps=[float(np.exp(-t*flat).sum()-np.exp(-t*e).sum()) for t in times]
        out[ctype(p)].append((diff,z,gaps))
    return {k:dict(count=len(v),excess_min=min(x[0] for x in v),excess_max=max(x[0] for x in v),
        zeros=sorted({x[1] for x in v}),min_heat_gaps=np.min([x[2] for x in v],axis=0).tolist())
        for k,v in sorted(out.items())}
def cycle(n):
    base,z=spec(ring(n,ID)); tw,zt=spec(ring(n,SWAP))
    j=np.arange(n); p=4*np.sin(np.pi*j/n)**2; a=4*np.sin(np.pi*(j+.5)/n)**2
    target=np.sort(np.concatenate([p,p,p,a]))
    return dict(n=n,zero_modes=[z,zt],excess=e0(tw)-e0(base),
        analytic_excess=float(.5*(np.sqrt(a).sum()-np.sqrt(p).sum())),
        spectrum_error=float(max(abs(target-tw))))
def check_crossing():
    # Other fractions are spectators, sorted above the pair.
    a=b=.12; d=.04; steps=[1e-3,1e-5,1e-7]
    def f(s):return np.array([a-s,a+s,.20,.25,.31])
    g=np.array([b-d,b+d,.20,.25,.31])
    def v(s):return float(np.sum(cost(np.sort(f(s))-g)))
    slope=2*(d+.5*d**3)
    q=np.array([.03,-.03,.01,-.01,0.])
    R=matrix(SWAP); avg=(np.eye(4)+R)/2
    return dict(c0=v(0),analytic_one_sided=[slope,-slope],
        numerical=[dict(step=h,left=(v(0)-v(-h))/h,right=(v(h)-v(0))/h) for h in steps],
        exchanged_edge_cost=float(sum(cost(q-q[SWAP]))),
        physical_kinetic_jump_norm_sq=float(sum((q-q[SWAP])**2)),
        rank_exchange_det=float(np.linalg.det(R)),averaged_transport_singular_values=np.linalg.svd(avg,compute_uv=False).tolist(),
        full_fraction_gradient_norm=float(np.linalg.norm((f(.005)-g)+.5*(f(.005)-g)**3)))
def control(n,edges,w,m,psets,rng):
    A=H(n,edges,w,m,[ID]*len(edges)); base,z=spec(A)
    scale=float(max(np.diag(A))); ts=np.array([.05,.5,2,8,32])/scale
    h0=np.array([np.exp(-t*base).sum() for t in ts]); results={}
    for k,ps in psets.items():
        S=H(n,edges,w,m,ps); e,zz=spec(S)
        group,_=group_and_tree(n,edges,directed(edges,ps))
        vals=np.array([np.exp(-t*e).sum() for t in ts]); gaps=h0-vals
        # Matched signed diagnostic with a common dimensionless positive shift = max diagonal.
        # No physical regulator: computing an algebraic cancellation identity.
        shift=scale
        loggap=float(.5*(np.log(e+shift).sum()-np.log(base+shift).sum()))
        results[k]=dict(zeros=zz,expected_zeros=group['exact_invariant_sumzero_modes'],
            holonomy_order=group['holonomy_group_order'],nonidentity_loops=group['nonidentity_basis_loops'],
            energy=e0(e),excess=e0(e)-e0(base),excess_per_cell=(e0(e)-e0(base))/n,
            eigen_match_abs=float(max(abs(e-base))),
            heat_gaps=gaps.tolist(),shifted_logdet_gap=loggap,same_spectrum_signed_pair_gap=loggap-loggap)
    return dict(cells=n,edges=len(edges),base_energy=e0(base),mass_range=[float(min(m)),float(max(m))],
        weight_range=[float(min(w)),float(max(w))],max_diagonal=scale,scaled_heat_times=[.05,.5,2,8,32],cases=results)
def all_perms(n,edges,rng,shared_p=None,rank_p=None):
    registries=[rng.permutation(5) for _ in range(n)]
    flat=[registries[v][inv(registries[u])] for u,v in edges]
    # Locate one non-bridge by walking with edge omitted.
    for j,(u,v) in enumerate(edges):
        adj=[[] for _ in range(n)]
        for k,(a,b) in enumerate(edges):
            if k!=j: adj[a].append(b);adj[b].append(a)
        seen={u}; stack=[u]
        while stack:
            a=stack.pop()
            for b in adj[a]:
                if b not in seen: seen.add(b);stack.append(b)
        if v in seen:break
    defect=[ID.copy() for _ in edges];defect[j]=SWAP.copy()
    cases=dict(identity=[ID]*len(edges),site_gauge_flat=flat,single_nonbridge_twist=defect,
        random_links=[rng.permutation(5) for _ in edges])
    if shared_p is not None:cases['shared_face']=shared_p
    if rank_p is not None:cases['facet_rank_flat']=rank_p
    return cases
def arbitrary():
    rng=np.random.default_rng(SEED)
    n=6; ed=[(0,1),(0,2),(0,5),(1,2),(1,3),(2,4),(3,4),(3,5),(4,5)]
    w=np.array([.5,1,2,.3,1.3,.8,2.2,.7,1.8]); m=np.array([.8,1.1,1.7,.6,.9,1.3])
    return control(n,ed,w,m,all_perms(n,ed,rng),rng)
def geom(points):
    rng=np.random.default_rng(SEED); X=rng.random((points,4))
    tri=Delaunay(X); S=tri.simplices; n=len(S); ed=edges_of(tri)
    A=X[S]; vol=np.abs(np.linalg.det(A[:,1:]-A[:,:1]))/24
    ctr=A.mean(axis=1)
    w=[]
    for u,v in ed:
        pts=X[sorted(set(S[u])&set(S[v]))]
        area=np.prod(np.linalg.svd(pts[1:]-pts[:1],compute_uv=False))/6
        w.append(area/np.linalg.norm(ctr[u]-ctr[v]))
    w=np.array(w); w/=np.median(w); vol/=np.median(vol)
    ranks=np.argsort(faces(X,S),axis=1)
    cases=all_perms(n,ed,rng,[shared(S[u],S[v]) for u,v in ed],
        [rankperm(ranks[u],ranks[v]) for u,v in ed])
    return dict(points=points,**control(n,ed,w,vol,cases,rng))
def run():
    start=time.process_time()
    tr=triangles(); cy=[cycle(n) for n in (3,5,9)]; cross=check_crossing()
    gr=[arbitrary(),geom(12),geom(18)]
    checks=dict(triangle_classes=(len(tr)==7 and sum(x['count'] for x in tr.values())==120 and
        all(abs(x['excess_min'])<1e-9 if k=='1+1+1+1+1' else x['excess_min']>0 for k,x in tr.items())),
        cycles=all(r['spectrum_error']<1e-10 and abs(r['excess']-r['analytic_excess'])<1e-9 and r['excess']>0 for r in cy),
        crossing=(abs(cross['numerical'][-1]['left']-cross['analytic_one_sided'][0])<1e-6 and
          abs(cross['numerical'][-1]['right']-cross['analytic_one_sided'][1])<1e-6 and
          cross['averaged_transport_singular_values'][-1]<1e-12),
        graph=all((r['zeros']==r['expected_zeros'] and min(r['heat_gaps'])>-1e-8 and
            (abs(r['excess'])<1e-7 and r['eigen_match_abs']<1e-8*g['max_diagonal'] if r['holonomy_order']==1
             else r['excess']>1e-9 and r['shifted_logdet_gap']>0))
             for g in gr for r in g['cases'].values()))
    return dict(study='EX-GC174U',seed=SEED,triangle=tr,cycles=cy,crossing=cross,graphs=gr,
        checks=checks,pass_all=all(checks.values()),platform=platform.platform(),
        python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
        processes=1,numerical_threads=1,process_cpu_seconds=time.process_time()-start)
if __name__=='__main__':
    r=run()
    path=Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'results/EX-GC174/EX-GC174U_desk.json'
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(r,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print('checks',r['checks'],'cpu seconds',r['process_cpu_seconds'])
    sys.exit(0 if r['pass_all'] else 1)
