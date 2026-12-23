"""EX-GC174T: tiny deterministic flat complexes, no physical vacuum determinant.
Usage: python src/exgc174t.py [output.json]
"""
import os
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="1"
import math,json,sys,time,platform
from pathlib import Path
from collections import deque,Counter,defaultdict
from itertools import permutations,combinations
import numpy as np
import scipy
from scipy.spatial import Delaunay
from scipy.linalg import expm
ROOT=Path(__file__).resolve().parents[1]
ID=np.arange(5)
PERMS=np.array(list(permutations(range(5))))
Q=np.zeros((5,4))
for k in range(1,5):
    Q[:k,k-1]=1/math.sqrt(k*(k+1));Q[k,k-1]=-k/math.sqrt(k*(k+1))

def comp(a,b):return a[b]
def inv(p):return np.argsort(p)
def shared(s,t):
    d={int(v):i for i,v in enumerate(t)}
    new=list(set(t)-set(s))
    if len(new)!=1:raise ValueError("not a shared face")
    return np.array([d[int(v)] if v in d else d[int(new[0])] for v in s])
def ranks(f):
    return np.argsort(f,axis=-1,kind="stable")
def rankperm(a,b):
    p=np.empty(5,int);p[a]=b;return p
def faces(X,S):
    vals=[]
    for j in range(5):
        V=X[np.delete(S,j,axis=1)]
        # proper Euclidean tetrahedron 3-volume in ambient 4D
        sing=np.linalg.svd(V[:,1:]-V[:,0:1],compute_uv=False)
        vals.append(np.prod(sing,axis=1)/6.)
    A=np.stack(vals,axis=1)
    return A/A.sum(axis=1,keepdims=True)
def cost(d):return .5*d*d+.125*d**4
def parity(p):return (-1)**sum(p[i]>p[j] for i in range(5) for j in range(i+1,5))
def summary(v):
    v=np.asarray(v,float)
    return dict(min=float(np.min(v)),median=float(np.median(v)),max=float(np.max(v)),mean=float(np.mean(v)))

def edges_of(tri):
    return sorted((i,int(j)) for i,row in enumerate(tri.neighbors) for j in row if i<j)
def directed(edges,ps):
    d={}
    for (u,v),p in zip(edges,ps):d[u,v]=p;d[v,u]=inv(p)
    return d
def group_and_tree(N,edges,pd):
    adj=[[] for _ in range(N)]
    for u,v in edges:adj[u].append(v);adj[v].append(u)
    F={0:ID.copy()};tree=set();stack=deque([0])
    while stack:
        u=stack.popleft()
        for v in adj[u]:
            if v not in F:
                F[v]=comp(pd[u,v],F[u]);tree.add(tuple(sorted((u,v))));stack.append(v)
    if len(F)!=N:raise ValueError("disconnected test complex")
    gens=[];odd=0
    for u,v in edges:
        if (u,v) in tree:continue
        h=comp(inv(F[v]),comp(pd[u,v],F[u]))
        if not np.array_equal(h,ID):gens.append(tuple(h));odd+=parity(h)<0
    uniq=sorted(set(gens));seen={tuple(ID)};todo=deque([ID])
    gg=[np.array(g) for g in uniq]
    while todo:
        a=todo.popleft()
        for b in gg:
            c=comp(a,b);key=tuple(c)
            if key not in seen:seen.add(key);todo.append(c)
    orbs=[];left=set(range(5))
    while left:
        i=min(left);orbit={g[i] for g in seen};orbs.append([int(x) for x in sorted(orbit)]);left-=orbit
    return dict(cycle_basis=len(edges)-N+1,nonidentity_basis_loops=len(gens),odd_basis_loops=int(odd),
                distinct_nonidentity_generators=len(uniq),holonomy_group_order=len(seen),
                group_orbits=orbs,exact_invariant_sumzero_modes=len(orbs)-1),adj

def hinge_cycles(S,adj,ps,pr):
    groups=defaultdict(list)
    for i,s in enumerate(S):
        for h in combinations(sorted(s),3):groups[h].append(i)
    counts=Counter();excluded=0;bad=0;bad_rank=0;examples=[]
    for h,cells in groups.items():
        cset=set(cells);ng={i:[j for j in adj[i] if j in cset] for i in cells}
        if any(len(g)!=2 for g in ng.values()):excluded+=1;continue
        start=min(cells);path=[start];prev=-1;u=start
        while True:
            v=next(j for j in ng[u] if j!=prev)
            if v==start:break
            if v in path:break
            path.append(v);prev,u=u,v
        if len(path)!=len(cells) or v!=start:excluded+=1;continue
        H=ID.copy();R=ID.copy()
        for u,v in zip(path,path[1:]+path[:1]):H=comp(ps[u,v],H);R=comp(pr[u,v],R)
        n=len(path);counts[n]+=1
        nonfixed=int(sum(H!=ID))
        if nonfixed!=(2 if n%2 else 0) or parity(H)!=(-1)**n:bad+=1
        if not np.array_equal(R,ID):bad_rank+=1
        if len(examples)<4 and n%2:examples.append(path+[start])
    N=sum(counts.values());odd=sum(v for k,v in counts.items() if k%2)
    return dict(hist=dict(sorted(counts.items())),closed_hinges=N,odd_hinges=odd,odd_fraction=odd/N,
                excluded_open_or_noncycle=excluded,shared_parity_fail=bad,rank_holonomy_fail=bad_rank),examples

def geom_maps(X,S):
    J=np.einsum("svi,vk->sik",X[S],Q)
    A,_,B=np.linalg.svd(J)
    O=A@B
    return J,O
def edge_maps(J,O,u,v):
    return np.linalg.solve(J[v],J[u]),O[v].T@O[u]
def affine_checks(X,S,edges,loops,Xrot,Srel,perms):
    J,O=geom_maps(X,S); Jr,Or=geom_maps(Xrot,S); Jp,Op=geom_maps(X,Srel)
    M=np.swapaxes(J,1,2)@J
    relabel=np.stack([Q.T@Q[p] for p in perms])
    defect=[];metric=[];polar=[];rot=[];lab=[];looperr=[];polloop=[]
    for u,v in edges:
        A,B=edge_maps(J,O,u,v);Ar,Br=edge_maps(Jr,Or,u,v);Ap,Bp=edge_maps(Jp,Op,u,v)
        defect.append(np.linalg.norm(A.T@A-np.eye(4))/2)
        metric.append(np.linalg.norm(A.T@M[v]@A-M[u])/np.linalg.norm(M[u]))
        polar.append(np.max(abs(B.T@B-np.eye(4))))
        rot.append(max(np.linalg.norm(Ar-A)/max(1.,np.linalg.norm(A)),np.max(abs(Br-B))))
        expo=relabel[v]@A@relabel[u].T;expb=relabel[v]@B@relabel[u].T
        lab.append(max(np.linalg.norm(Ap-expo)/max(1.,np.linalg.norm(Ap)),np.max(abs(Bp-expb))))
    for path in loops:
        H=np.eye(4);P=np.eye(4)
        for u,v in zip(path,path[1:]):
            A,B=edge_maps(J,O,u,v);H=A@H;P=B@P
        looperr.append(np.max(abs(H-np.eye(4))));polloop.append(np.max(abs(P-np.eye(4))))
    return dict(affine_fraction_norm_defect=summary(defect),pullback_metric_relative_error=float(max(metric)),
                polar_norm_error=float(max(polar)),rotation_equivariance_error=float(max(rot)),
                relabel_equivariance_error=float(max(lab)),affine_loop_error=float(max(looperr,default=0)),
                polar_loop_error=float(max(polloop,default=0)),loop_controls=len(loops),
                J_condition=summary(np.linalg.cond(J)))

def test_sample(n):
    rng=np.random.default_rng(17420261223)
    X=rng.uniform(0,1,(n,4));tri=Delaunay(X);S=tri.simplices;N=len(S)
    E=edges_of(tri);u=np.array([a for a,b in E]);v=np.array([b for a,b in E])
    f=faces(X,S);order=ranks(f);gaps=np.diff(np.sort(f,axis=1),axis=1).min(axis=1)
    sp=np.stack([shared(S[a],S[b]) for a,b in E])
    rp=np.stack([rankperm(order[a],order[b]) for a,b in E])
    sd=directed(E,sp);rd=directed(E,rp)
    gs,adj=group_and_tree(N,E,sd);gr,_=group_and_tree(N,E,rd)
    hinge,loops=hinge_cycles(S,adj,sd,rd)
    d=f[u,None,:]-f[v][:,PERMS]
    costs=cost(d).sum(axis=-1)
    best=np.min(costs,axis=1);gap=np.partition(costs,1,axis=1)[:,1]-best
    chosen=cost(f[u]-np.take_along_axis(f[v],rp,axis=1)).sum(1)
    sh=cost(f[u]-np.take_along_axis(f[v],sp,axis=1)).sum(1)
    preserved=np.sum(S[u]==np.take_along_axis(S[v],rp,axis=1),axis=1)
    R,_=np.linalg.qr(rng.normal(size=(4,4)))
    Xrot=X@R+rng.normal(size=4)
    fr=faces(Xrot,S);ordr=ranks(fr)
    perms=np.stack([rng.permutation(5) for _ in range(N)])
    Srel=np.take_along_axis(S,perms,axis=1);fp=faces(X,Srel);ordp=ranks(fp)
    relerr=float(np.max(abs(fp-np.take_along_axis(f,perms,axis=1))))
    matcherr=0
    for row,(a,b) in enumerate(E):
        ar=rankperm(ordr[a],ordr[b])
        ap=rankperm(ordp[a],ordp[b])
        pp=inv(perms[b])[rp[row][perms[a]]]
        ep=inv(perms[b])[sp[row][perms[a]]]
        matcherr+=int(not np.array_equal(ar,rp[row]) or not np.array_equal(ap,pp)
                        or not np.array_equal(shared(Srel[a],Srel[b]),ep))
    # Local internal q in facet rank coordinates. Permutation preserves U and squared norm.
    z=rng.normal(scale=.03,size=(N,5));z-=z.mean(1,keepdims=True)
    q=np.empty_like(z);np.put_along_axis(q,order,z,axis=1)
    dl=q[u]-np.take_along_axis(q[v],rp,axis=1);dg=z[u]-z[v]
    e1=cost(dl).sum(1);e2=cost(dg).sum(1)
    shears=[]
    for eps in [1e-4,1e-3,1e-2]:
        A=np.eye(4);A[0,1]=eps # det=1 fixed topology
        f2=faces(X@A,S);o2=ranks(f2)
        rp2=np.stack([rankperm(o2[a],o2[b]) for a,b in E])
        shears.append(dict(eps=eps,cells_changed=int(sum(np.any(o2!=order,axis=1))),
                           edges_changed=int(sum(np.any(rp2!=rp,axis=1))),
                           rank_cell_fraction=float(np.mean(np.any(o2!=order,axis=1))),
                           rank_edge_fraction=float(np.mean(np.any(rp2!=rp,axis=1)))))
    af=affine_checks(X,S,E,loops,Xrot,Srel,perms)
    return dict(points=n,cells=N,edges=len(E),shared_connection=gs,rank_connection=gr,hinges=hinge,
                facet_adjacent_sorted_gap=summary(gaps),assignment_second_best_gap=summary(gap),
                rank_minimizer_max_abs=float(np.max(abs(chosen-best))),
                numerical_ties_gap_below_1e_12=int(sum(gap<1e-12)),
                shared_cost_total=float(sum(sh)),rank_cost_total=float(sum(chosen)),
                shared_to_rank_cost_ratio=float(sum(sh)/sum(chosen)),
                shared_vertex_preservation_mean=float(np.mean(preserved)),
                full_shared_face_matches=int(sum(preserved==4)),
                rotation_frac_error=float(np.max(abs(fr-f))),relabel_frac_error=relerr,
                transport_equivariance_fail_links=matcherr,
                rank_q_cost_max_abs=float(np.max(abs(e1-e2))),
                rank_q_quadratic_max_abs=float(np.max(abs(np.sum(dl*dl,axis=1)-np.sum(dg*dg,axis=1)))),
                shears=shears,affine_and_polar=af)

def regular_control():
    X=Q.copy();S=np.arange(5)[None,:];base=faces(X,S)[0]
    H=np.array([[.7,.16,-.23,.12],[.16,-.2,.07,.3],[-.23,.07,-.4,.1],[.12,.3,.1,-.1]])
    H-=np.eye(4)*np.trace(H)/4
    eps=1e-7
    fp=faces(X@expm(eps*H),S)[0];fm=faces(X@expm(-eps*H),S)[0]
    return dict(equal_fractions=base.tolist(),equal_range=float(np.ptp(base)),
                perturbation=eps,plus_order=ranks(fp).tolist(),minus_order=ranks(fm).tolist(),
                plus_fraction_range=float(np.ptp(fp)),minus_fraction_range=float(np.ptp(fm)),
                orders_differ=bool(np.any(ranks(fp)!=ranks(fm))))

def odd_cycle_controls():
    records=[];maxerr=0.
    P=np.eye(5)[[1,0,2,3,4]]
    O=Q.T@P@Q
    for n in range(3,15,2):
        D=np.zeros((4*n,4*n))
        for j in range(n):
            a=slice(4*j,4*j+4);b=slice(4*((j+1)%n),4*((j+1)%n)+4)
            D[a,a]=-np.eye(4);D[a,b]=O if j==n-1 else np.eye(4)
        vals=np.linalg.eigvalsh(D.T@D)
        p=4*np.sin(np.pi*np.arange(n)/n)**2
        anti=4*np.sin(np.pi*(np.arange(n)+.5)/n)**2
        target=np.sort(np.concatenate([p,p,p,anti]));err=float(np.max(abs(vals-target)));maxerr=max(maxerr,err)
        records.append(dict(n=n,zero_modes=int(sum(abs(vals)<1e-10)),twisted_branch_min_sq=float(min(anti)),
                            spectrum_match_abs=err,twist_holonomy_eigenvalues=np.linalg.eigvalsh(O).tolist()))
    return dict(rows=records,maxerr=maxerr)

def run():
    t0=time.process_time()
    rows=[test_sample(n) for n in [48,96]]
    reg=regular_control();cycle=odd_cycle_controls()
    checks=all(
        x["hinges"]["shared_parity_fail"]==0 and x["hinges"]["rank_holonomy_fail"]==0
        and x["rank_connection"]["exact_invariant_sumzero_modes"]==4
        and x["rank_connection"]["holonomy_group_order"]==1
        and x["rank_minimizer_max_abs"]<1e-13 and x["rotation_frac_error"]<1e-12
        and x["relabel_frac_error"]<1e-12 and x["transport_equivariance_fail_links"]==0
        and x["rank_q_cost_max_abs"]<1e-12 and x["rank_q_quadratic_max_abs"]<1e-12
        and all(x["affine_and_polar"][key]<1e-8 for key in
                ["pullback_metric_relative_error","polar_norm_error","rotation_equivariance_error",
                 "relabel_equivariance_error","affine_loop_error","polar_loop_error"])
        for x in rows)
    checks=checks and cycle["maxerr"]<1e-12 and reg["equal_range"]<1e-12 and reg["orders_differ"]
    return dict(study="EX-GC174T",kind="tiny flat geometry desk checks; no gravity calculation",
                seed=17420261223,samples=rows,regular_control=reg,isolated_cycle=cycle,
                check_pass=bool(checks),platform=platform.platform(),python=platform.python_version(),
                numpy=np.__version__,scipy=scipy.__version__,worker_processes=1,
                process_cpu_seconds=time.process_time()-t0)
if __name__=="__main__":
    r=run()
    out=Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/"results/EX-GC174/EX-GC174T_desk.json"
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print(json.dumps(r,indent=2))
    sys.exit(0 if r["check_pass"] else 1)

