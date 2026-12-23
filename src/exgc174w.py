"""EX-GC174W: support/contact, proper-face candidate action, local update desk checks.
Run python src/exgc174w.py [output.json] from repository root.
"""
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[k]="1"
import sys,json,time,platform,math
from pathlib import Path
import numpy as np
import scipy
from scipy.spatial import Delaunay,ConvexHull
from exgc174t import Q,ID,inv,edges_of
from exgc171 import G,G5
ROOT=Path(__file__).resolve().parents[1]
SEED=17420261224
T=.5
SW=np.array([1,0,2,3,4])
def rho(p):return Q.T@np.eye(5)[:,p]@Q
def volume(x):
    d=len(x)-1
    return float(np.prod(np.linalg.svd(x[1:]-x[:1],compute_uv=False))/math.factorial(d))
def archive_counts():
    rows=[]
    for name,stage,key in (("T","EX-GC174T_desk.json","samples"),("U","EX-GC174U_desk.json","graphs")):
        p=ROOT/"results/EX-GC174"/stage
        for r in json.loads(p.read_text())[key]:
            if "points" in r:
                rows.append(dict(stage=name,points=r["points"],cells=r["cells"],
                    scalar_vs_fermion_count=r["cells"]/r["points"],
                    uncompensated_scalar_fraction=1-r["points"]/r["cells"]))
    return rows
def facet(x,i):
    p=np.delete(x,i,axis=0)
    _,_,vh=np.linalg.svd(p[1:]-p[:1],full_matrices=True)
    n=vh[-1]
    if n@(p.mean(axis=0)-x[i])<0:n=-n
    return volume(p),n,p
def split_port_areas(p):
    c=p.mean(axis=0);scale=5**(-1/3)
    # Intrinsic projection to a 3D Euclidean orthonormal face basis.
    _,_,vh=np.linalg.svd(p[1:]-p[:1],full_matrices=False)
    z=(p-c)@vh.T
    z0=z*scale
    a0=volume(p)
    values=[volume(c+(p-c)*scale)]
    for k in range(4):
        # convex hull of the two similar triangles, a truncated cone over each side
        ids=[j for j in range(4) if j!=k]
        v=np.vstack([z[ids],z0[ids]])
        values.append(float(ConvexHull(v).volume))
    return np.array(values)/a0
def stats(x):
    x=np.asarray(x,float)
    return dict(min=float(x.min()),median=float(np.median(x)),max=float(x.max()),
        rms=float(np.sqrt(np.mean(x*x))))
def geom(n):
    rng=np.random.default_rng(SEED);X=rng.random((n,4));tri=Delaunay(X);S=tri.simplices
    A=X[S];V=np.array([volume(x) for x in A])
    ctr=A.mean(axis=1)
    cc=np.linalg.solve(2*(A[:,1:]-A[:,:1]),((A[:,1:]**2).sum(2)-(A[:,:1]**2).sum(2))[...,None])[...,0]
    ed=edges_of(tri);face=[];fn=[];face_id=[];closed=np.all(tri.neighbors>=0,axis=1)
    closure=[];areas=[]
    for s in range(len(S)):
        facevals=[facet(A[s],i) for i in range(5)]
        areas.append([v[0] for v in facevals]);closure.append(np.linalg.norm(sum(a*z for a,z,p in facevals))/sum(v[0] for v in facevals))
    for u,v in ed:
        i=int(np.flatnonzero(~np.isin(S[u],S[v]))[0]);j=int(np.flatnonzero(~np.isin(S[v],S[u]))[0])
        a,z,p=facet(A[u],i);b,zz,pp=facet(A[v],j)
        face.append(a);fn.append(z);face_id.append((i,j))
    return rng,X,tri,S,V,ctr,cc,ed,np.array(face),np.array(fn),face_id,closed,closure
def affine_metrics(V,ctr,cc,ed,area,norm,closed):
    N=len(V); dd=[]; an=[];vals={}
    for (u,v),n in zip(ed,norm):
        d=cc[v]-cc[u];dd.append(float(d@n));an.append(float(np.linalg.norm(d-(d@n)*n)/np.linalg.norm(d)))
    for name,Z in (("centroid",ctr),("circumcenter",cc)):
        M=np.zeros((N,4,4));W=np.zeros((N,4));WL=np.zeros((N,4))
        ell=float(np.median([np.linalg.norm(Z[v]-Z[u]) for u,v in ed]))
        for (u,v),a,n in zip(ed,area,norm):
            d=Z[v]-Z[u];t=a*np.outer(n,d)/2
            M[u]+=t;M[v]+=t
            W[u]-=a*d/2;W[v]+=a*d/2
            wa=a*ell/np.linalg.norm(d)
            WL[u]-=wa*d/2;WL[v]+=wa*d/2
        M/=V[:,None,None];W/=V[:,None];WL/=V[:,None]
        # rotation: tensor transforms R M R^T when vectors transformed by R.
        rot=np.linalg.qr(np.random.default_rng(733).normal(size=(4,4)))[0]
        mr=np.zeros_like(M)
        for (u,v),a,n in zip(ed,area,norm):
            t=a*np.outer(rot@n,rot@(Z[v]-Z[u]))/2;mr[u]+=t;mr[v]+=t
        mr/=V[:,None,None]
        cov=np.max(abs(mr-np.einsum('ij,sjk,lk->sil',rot,M,rot)))
        vals[name]=dict(full_cells=int(closed.sum()),gradient_relative_frobenius=stats(np.linalg.norm(M[closed]-np.eye(4),axis=(1,2))/2),
            W_area_on_linear=stats(np.linalg.norm(W[closed],axis=1)),
            W_distance_on_linear=stats(np.linalg.norm(WL[closed],axis=1)),median_center_distance=ell,rotation_covariance_abs=float(cov))
    return dict(circumcenter_oriented_distance=stats(dd),circumcenter_alignment_defect=stats(an),**vals)
def contact(A,V,S,ed,face_id,area):
    # Actual exterior child patches: child i omits original vertex i, contains one interior point.
    incidence=np.zeros((5,5),int)
    for i in range(5):
        child=set(range(5))-{i}
        for j in range(5):
            face=set(range(5))-{j}
            incidence[i,j]=int(face.issubset(child))
    cross_ranks=[]
    for (i,j) in face_id:cross_ranks.append(int(np.linalg.matrix_rank(np.outer(Q[i],Q[j]),tol=1e-12)))
    # Proper area of internal subfacet at barycenter; complete graph on child cells.
    X=A[S[0]]; y=X.mean(axis=0);L=np.zeros((5,5))
    for i in range(5):
        for j in range(i+1,5):
            a=volume(np.vstack([y,X[[k for k in range(5) if k not in (i,j)]]]))
            L[i,i]+=a;L[j,j]+=a;L[i,j]-=a;L[j,i]-=a
    ev=np.linalg.eigvalsh(Q.T@L@Q)
    # Compare port area fractions on all internal physical facets and a volume-preserving shear.
    maxerr=0.;relabel=0.;shear=0.
    B=np.eye(4);B[0,1]=.37
    for (u,v),(i,j) in zip(ed,face_id):
        p=np.delete(A[S[u]],i,axis=0);pp=np.delete(A[S[v]],j,axis=0)
        f=split_port_areas(p);maxerr=max(maxerr,float(max(abs(f-.2))))
        relabel=max(relabel,float(max(abs(f-split_port_areas(pp)))))
        shear=max(shear,float(max(abs(split_port_areas(p@B.T)-.2))))
    return dict(exterior_incidence=incidence.tolist(),cross_rank_min=min(cross_ranks),cross_rank_max=max(cross_ranks),
        five_port_rank=int(np.linalg.matrix_rank(Q.T@Q)),internal_K5_projected_area_eigenvalues=ev.tolist(),
        max_equal_port_fraction_error=maxerr,shared_face_port_fraction_error=relabel,sheared_port_fraction_error=shear)
def operators(V,ed,area,norm,ps=None,alt=None):
    n=len(V);dim=1 if ps is None else 4;N=n*dim
    W=np.zeros((N,N));C=np.zeros((4,N,N));I=np.eye(dim)
    for j,((u,v),a,normv) in enumerate(zip(ed,area,norm)):
        u0=slice(dim*u,dim*(u+1));v0=slice(dim*v,dim*(v+1))
        P=I if ps is None else rho(ps[j])
        aW=a if alt is None else a*alt[j]
        z=a/(2*np.sqrt(V[u]*V[v]));w=aW/(2*np.sqrt(V[u]*V[v]))
        C[:,u0,v0]+=z*normv[:,None,None]*P.T;C[:,v0,u0]-=z*normv[:,None,None]*P
        W[u0,u0]+=aW/(2*V[u])*I;W[v0,v0]+=aW/(2*V[v])*I
        W[v0,u0]-=w*P;W[u0,v0]-=w*P.T
    return C,W
def H(C,W,k):
    lam=2*(1-np.cos(k))
    return sum(c.T@c for c in C)+W@W+T*lam*(T*np.eye(len(W))+W)
def D(C,W,k):
    I=np.eye(len(W));I4=np.eye(4)
    return np.kron(W+T*(1-np.cos(k))*I,I4)+sum(np.kron(c,g) for c,g in zip(C,G))-1j*T*np.sin(k)*np.kron(I,G5)
def comm(a,b):return a@b-b@a
def log_b(C,W,theta,n=4,repeat=1):
    total=0.;mine=1e99;zero=0
    # compute shared external matrix once
    ext=sum(c.T@c for c in C)+W@W;Id=np.eye(len(W))
    for j in range(n):
        lam=2*(1-np.cos((2*np.pi*j+theta)/n))
        e=np.linalg.eigvalsh(ext+T*lam*(T*Id+W))
        scale=max(1.,float(max(abs(e))));tol=1e-12*scale;mine=min(mine,float(min(e)))
        if min(e)<-tol:raise ValueError("not PSD")
        zero+=int(sum(e<=tol))
        if min(e)>tol:total+=.5*repeat*float(np.log(e).sum())
    return dict(half_logdet=total if zero==0 else None,minimum=mine,numerical_nulls=zero*repeat)
def action(rng,V,ed,area,norm,ctr,cc,closed):
    n=len(V);C,W=operators(V,ed,area,norm)
    # compare two count-compatible Wilson choices at same geometry and normalization
    d=np.array([np.linalg.norm(cc[v]-cc[u]) for u,v in ed])
    _,Wa=operators(V,ed,area,norm,alt=np.median(d)/d)
    k=np.pi/4
    B=H(C,W,k);F=D(C,W,k);F2=F.conj().T@F
    extra=sum(np.kron(comm(W,c),g) for c,g in zip(C,G))-sum(
        np.kron(comm(C[i],C[j]),G[i]@G[j]) for i in range(4) for j in range(i+1,4))
    R=F2-np.kron(B,np.eye(4))
    ev=np.linalg.eigvalsh(B);fv=np.linalg.eigvalsh(F2)
    # equal-port mass/area factor 1/5 cancels out in canonical operator
    c5,w5=operators(V/5,ed,area/5,norm)
    equal_port_error=max(float(np.max(abs(c5-C))),float(np.max(abs(w5-W))))
    # site gauge chart maps
    gauges=[rng.permutation(5) for _ in range(n)]
    chart=[gauges[v][inv(gauges[u])] for u,v in ed]
    # pick first nonbridge edge
    for idx,(u,v) in enumerate(ed):
        adj=[[] for _ in range(n)]
        for j,(a,b) in enumerate(ed):
            if j!=idx:adj[a].append(b);adj[b].append(a)
        seen={u};stack=[u]
        while stack:
            i=stack.pop()
            for j in adj[i]:
                if j not in seen:seen.add(j);stack.append(j)
        if v in seen:break
    defect=[ID.copy() for _ in ed];defect[idx]=SW.copy()
    cases={"site_gauge":chart,"single_transposition":defect,
           "random_links":[rng.permutation(5) for _ in ed]}
    base={str(theta):log_b(C,W,theta,repeat=4) for theta in (np.pi,0.)}
    f_eff=-sum(float(np.linalg.slogdet(D(C,W,(2*np.pi*j+np.pi)/4))[1]) for j in range(4))
    results={}
    for name,ps in cases.items():
        Cs,Ws=operators(V,ed,area,norm,ps)
        v={}
        for theta in (np.pi,0.):
            r=log_b(Cs,Ws,theta);b=base[str(theta)]["half_logdet"]
            r["signed_excess_neutral"]=None if r["half_logdet"] is None or b is None else r["half_logdet"]-b
            v[str(theta)]=r
        if name=="site_gauge":
            # all base entries diagonal in internal index; compare covariant version explicitly
            P=np.zeros((4*n,4*n))
            for i,g in enumerate(gauges):P[4*i:4*i+4,4*i:4*i+4]=rho(g)
            v["gauge_matrix_abs_error"]=float(max(np.max(abs(Cs[i]-P@np.kron(C[i],np.eye(4))@P.T)) for i in range(4)))
        if name=="single_transposition":
            # energy of a fixed mass-normalized harmonic coordinate. This is a
            # demonstration of a change, not a classical ground-state preference.
            q=rng.normal(size=4*n);q/=np.linalg.norm(q)
            du=float(.5*q@(H(Cs,Ws,k)-np.kron(B,np.eye(4)))@q)
            p=np.sqrt(2*abs(du)+1)
            pp=np.sqrt(p*p-2*du)
            v["fixed_q_energy_change"]=du
            v["kinetic_rescale_abs_jacobian"]=float(abs(p/pp))
            v["kinetic_rescale_energy_balance_error"]=float(abs((pp*pp-p*p)/2+du))
        results[name]=v
    return dict(base=base,neutral_fermion_action=f_eff,defect_edge=list(map(int,ed[idx])),cases=results,
        C_skew_error=float(max(np.max(abs(c+c.T)) for c in C)),
        W_sym_error=float(np.max(abs(W-W.T))),W_constant_error=float(np.max(abs(W@np.sqrt(V)))),
        C_complete_constant_error=float(np.max(abs(np.stack([c@np.sqrt(V) for c in C])[:,closed]))),
        equal_port_error=equal_port_error,
        Wilson_choice_relative_norm=float(np.linalg.norm(W-Wa)/np.linalg.norm(W)),
        spin_remainder_relative_error=float(np.linalg.norm(R-extra)/np.linalg.norm(F2)),
        spin_remainder_relative_norm=float(np.linalg.norm(R)/np.linalg.norm(F2)),
        equal_twist_spectral_difference_relative=float(np.linalg.norm(fv-np.repeat(ev,4))/np.linalg.norm(fv)),
        scalar_min_at_equal_antiphase=float(min(ev)))
def run():
    start=time.process_time();samples=[]
    for n in (12,18):
        rng,X,tri,S,V,ctr,cc,ed,ar,no,ids,closed,closure=geom(n)
        geo=affine_metrics(V,ctr,cc,ed,ar,no,closed)
        c=contact(X,V,S,ed,ids,ar)
        op=action(rng,V,ed,ar,no,ctr,cc,closed)
        samples.append(dict(points=n,cells=len(S),links=len(ed),proper_volume_sum=float(sum(V)),complete_cells=int(closed.sum()),
            volume_stats=stats(V),max_face_closure=float(max(closure)),geometry=geo,contact=c,action=op))
    checks=dict(contact=all(x["contact"]["cross_rank_min"]==1 and x["contact"]["cross_rank_max"]==1 and
        x["contact"]["five_port_rank"]==4 and x["contact"]["max_equal_port_fraction_error"]<1e-12
        and x["contact"]["sheared_port_fraction_error"]<1e-12 for x in samples),
        geometry=all(x["max_face_closure"]<1e-10 and x["geometry"]["circumcenter_oriented_distance"]["min"]>0
        and x["geometry"]["circumcenter_alignment_defect"]["max"]<1e-8 for x in samples),
        action=all(x["action"]["C_skew_error"]<1e-10 and x["action"]["W_sym_error"]<1e-10
        and x["action"]["equal_port_error"]<1e-8 and x["action"]["spin_remainder_relative_error"]<1e-10
        and x["action"]["scalar_min_at_equal_antiphase"]>0 for x in samples),
        gauge=all(abs(x["action"]["cases"]["site_gauge"][str(np.pi)]["signed_excess_neutral"])<1e-6
        and x["action"]["cases"]["site_gauge"]["gauge_matrix_abs_error"]<1e-8 for x in samples),
        local_update=all(abs(x["action"]["cases"]["single_transposition"]["fixed_q_energy_change"])>1e-8 for x in samples))
    return dict(study="EX-GC174W",seed=SEED,t=T,counts=archive_counts(),samples=samples,checks=checks,
        pass_all=all(checks.values()),process_cpu_seconds=time.process_time()-start,
        platform=platform.platform(),python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,processes=1,numerical_threads=1)
if __name__=="__main__":
    r=run()
    out=Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/"results/EX-GC174/EX-GC174W_desk.json"
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n",encoding="utf8")
    print("checks",r["checks"],"cpu seconds",r["process_cpu_seconds"])
    sys.exit(0 if r["pass_all"] else 1)

