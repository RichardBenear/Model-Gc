"""EX-GC174B/C analytical desk checks (no full vacuum integration or curved simulation).
Run: python src/exgc174bc.py results/EX-GC174/EX-GC174BC_desk.json
Uses the existing exgc171.py and archived EX-GC170/t2t4.json; one process.
"""
import os
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="1"
import sys,json,math,time,platform
from pathlib import Path
import numpy as np
import scipy
from scipy.linalg import expm
import exgc171 as G171

ROOT=Path(__file__).resolve().parents[1]
def simplex_volume(X):
    return abs(np.linalg.det((X[1:]-X[0]).T))/math.factorial(X.shape[1])

def fractions(X,y):
    V=simplex_volume(X)
    a=[]
    for i in range(len(X)):
        Z=X.copy();Z[i]=y
        a.append(simplex_volume(Z)/V)
    return np.array(a)

def orthobasis():
    # Deterministic Helmert columns, spanning sum-zero v in R^5.
    U=np.zeros((5,4))
    for k in range(1,5):
        U[:k,k-1]=1/math.sqrt(k*(k+1));U[k,k-1]=-k/math.sqrt(k*(k+1))
    return U

def jacobian(fun,x,h=1e-5):
    eye=np.eye(len(x))*h
    return np.column_stack([(fun(x+e)-fun(x-e))/(2*h) for e in eye])

def momentmap(v):
    # Smooth permutation invariants. Power sums 2..5 determine unordered fractions.
    return np.array([sum(v**k) for k in range(2,6)])

def P_between(a,b):
    shared=set(a)&set(b)
    if len(shared)!=4: raise ValueError("Expected four common vertices")
    old=(set(a)-set(b)).pop();new=(set(b)-set(a)).pop()
    P=np.zeros((5,5))
    for i,v in enumerate(a):
        P[b.index(new if v==old else v),i]=1.
    return P

def loop(n,rng,permuted):
    cells=[(0,1,2,3+i,3+(i+1)%n) for i in range(n)]
    if permuted: cells=[tuple(int(v) for v in rng.permutation(c)) for c in cells]
    H=np.eye(5)
    for a,b in zip(cells,cells[1:]+cells[:1]):H=P_between(a,b)@H
    Q=orthobasis();h=Q.T@H@Q
    return H,h,np.linalg.eigvalsh((h+h.T)/2)

def Bcheck():
    rng=np.random.default_rng(17420261223);Q=orthobasis()
    X=np.array([[0.,0.,0.,0.],[1.,.1,.2,-.1],[.2,1.1,-.1,.15],[.05,.1,.9,.1],[.1,-.2,.1,1.2]])
    v=np.array([.13,.18,.19,.23,.27]);y=v@X
    J=jacobian(lambda z:fractions(X,z),y)
    A=np.column_stack((np.ones(5),X))
    Jexact=np.linalg.inv(A)[1:,:].T
    inv=0.;permerr=0.
    for _ in range(20):
        rot,_=np.linalg.qr(rng.normal(size=(4,4)))
        # Also nonorthogonal affine transformation, applied to both parent and child.
        M=rot@np.diag(rng.uniform(.55,1.9,4))
        translation=rng.normal(size=4); xp=X@M+translation;yp=y@M+translation
        inv=max(inv,float(np.max(abs(fractions(xp,yp)-v))))
        p=rng.permutation(5)
        permerr=max(permerr,float(np.max(abs(fractions(X[p],y)-v[p]))))
    # Test invariant power sums in sum-zero coordinates at the equal-volume vacuum vs generic point.
    def analytic_invariant_J(w):
        return np.array([p*w**(p-1) for p in range(2,6)])@Q
    Jsym=analytic_invariant_J(np.ones(5)/5);Jgen=analytic_invariant_J(v)
    Jfd=jacobian(lambda z:momentmap(v+Q@z),np.zeros(4),h=1e-6)
    looprows=[];holerr=0.;relerr=0.
    for n in range(3,15):
        H,h,ev=loop(n,rng,False)
        Hg,hg,eg=loop(n,rng,True)
        target=np.array([-1 if n%2 else 1,1,1,1])
        holerr=max(holerr,float(np.max(abs(ev-target))))
        relerr=max(relerr,float(np.max(abs(ev-eg))))
        looprows.append(dict(n=n,H=H.tolist(),four_mode_eigenvalues=ev.tolist(),
                             relabel_eigenvalues=eg.tolist(),det_H=float(np.linalg.det(H)),
                             neg_modes=int(np.sum(ev<0))))
    archive=json.loads((ROOT/"results/EX-GC170/t2t4.json").read_text(encoding="utf-8"))
    hist=archive["flat4"]["n_hist"]; total=sum(hist.values()); odd=sum(v for k,v in hist.items() if int(k)%2)
    if total!=archive["flat4"]["hinges"]:raise ValueError("Archived histogram mismatch")
    # Quadratic internal ring Hessian with projected sum-zero fractions.
    T=shift(8,1); L=2*np.eye(8)-T-T.T; Hg=np.kron(L,Q.T@Q)
    ev=np.linalg.eigvalsh(Hg)
    return dict(fractions=fractions(X,y).tolist(),sum=float(sum(fractions(X,y))),
                rank=int(np.linalg.matrix_rank(Jexact)),jacobian_singular_values=np.linalg.svd(Jexact,compute_uv=False).tolist(),
                fd_jacobian_max_abs=float(np.max(abs(J-Jexact))),
                affine_and_rotation_max_abs=inv,relabel_max_abs=permerr,
                basis_orthonormal_error=float(np.max(abs(Q.T@Q-np.eye(4)))),
                sum_zero_basis_error=float(np.max(abs(Q.sum(axis=0)))),
                invariant_map_equal_vacuum_rank=int(np.linalg.matrix_rank(Jsym,tol=1e-12)),
                invariant_map_generic_rank=int(np.linalg.matrix_rank(Jgen,tol=1e-12)),
                invariant_map_generic_fd_error=float(np.max(abs(Jfd-Jgen))),
                invariant_map_generic_singular_values=np.linalg.svd(Jgen,compute_uv=False).tolist(),
                projected_ring_modes=int(len(ev)),projected_ring_zero_modes=int(np.sum(abs(ev)<1e-10)),
                projected_ring_lowest=float(ev[0]),
                loop_rows=looprows,parity_prediction_max_abs=holerr,relabel_holonomy_max_abs=relerr,
                archived_GC170_4D_histogram=hist,archived_total=total,archived_odd=odd,
                archived_odd_fraction=odd/total,archived_max_abs_flat_Regge_deficit=archive["flat4"]["eps_max_abs"])

def shift(n,twist_sign):
    T=np.zeros((n,n))
    for j in range(n):T[j,(j+1)%n]=twist_sign if j==n-1 else 1
    return T

def scalar_matrix(p,n,sign,t,r):
    S=float(sum(np.sin(p)**2));W=float(r*sum(1-np.cos(p)))
    T=shift(n,sign);I=np.eye(n)
    R=I-(T+T.T)/2; K=(T-T.T)/2
    X=W*I+t*R
    return S*I+X.T@X+t*t*K.T@K

def phases(n,sign):
    return (2*np.pi*np.arange(n)+(np.pi if sign<0 else 0))/n

def expected(p,n,sign,t,r):
    S=float(sum(np.sin(p)**2));W=float(r*sum(1-np.cos(p)))
    lam=2*(1-np.cos(phases(n,sign)))
    return S+W**2+t*(t+W)*lam

def actual_spinor(p,n,t):
    w=2;r=1
    gam=[]
    for j in range(n):
        S=expm(-(w*np.pi*j/(2*n))*G171.G12)
        Si=np.linalg.inv(S)
        gam.append([Si@g@S for g in G171.G])
    D=G171.D4_blocks(np.atleast_2d(p),gam,r)[0]+G171.ring_term(w,n,t=t)
    return np.linalg.svd(D,compute_uv=False)**2

def logsum(a):
    if min(a)<=1e-13:return None  # no finite pointwise logdet at exact zero; do not subtract.
    return float(sum(np.log(a)))

def Ccheck():
    rng=np.random.default_rng(17420261223)
    probes=[np.zeros(4),np.array([.1,0.,0.,0.]),np.array([np.pi/2,0.,0.,0.]),
        np.full(4,np.pi/2),np.full(4,np.pi)]
    probes+=list(rng.uniform(-np.pi,np.pi,(8,4)))
    t=.5;r=1.; checks=dict(actual_GC171_spectrum_abs=0.,scalar_square_spectrum_abs=0.,
        edge_mixed_form_abs=0.,normalized_moments_below_n_abs=0.,first_unmatched_moment_abs=0.,
        euclidean_min=math.inf,time_factor_min=math.inf,time_affine_abs=0.,
        sign_reversal_cross_check_abs=0.)
    rows=[]
    for n in (4,6,8,12):
        for i,p in enumerate(probes):
            S=float(sum(np.sin(p)**2));W=float(r*sum(1-np.cos(p)))
            A=2*(1-np.cos(p))
            # Exact equality to genuine GC171 in the same antiperiodic sector.
            f=expected(p,n,-1,t,r);b=expected(p,n,1,t,r)
            sv=actual_spinor(p,n,t)
            checks["actual_GC171_spectrum_abs"]=max(checks["actual_GC171_spectrum_abs"],
                float(np.max(abs(np.sort(sv)-np.sort(np.repeat(f,4))))))
            for sign,vals in [(1,b),(-1,f)]:
                z=np.linalg.eigvalsh(scalar_matrix(p,n,sign,t,r))
                checks["scalar_square_spectrum_abs"]=max(checks["scalar_square_spectrum_abs"],float(np.max(abs(np.sort(vals)-z))))
                k=phases(n,sign); lam=2*(1-np.cos(k))
                cross=sum(A[i]*A[j] for i in range(4) for j in range(i+1,4))/2
                edged=sum(A)+cross+t*t*lam+.5*t*sum(A)*lam
                checks["edge_mixed_form_abs"]=max(checks["edge_mixed_form_abs"],float(np.max(abs(vals-edged))))
                checks["euclidean_min"]=min(checks["euclidean_min"],float(z.min()))
                # Reversal conjugates mu. Whole t sign reversal changes only the cross term of squared spectrum.
                mu=t*(1-np.exp(1j*k));direct=S+(W+mu.real)**2+mu.imag**2
                flipped=S+(W-mu.real)**2+mu.imag**2
                checks["sign_reversal_cross_check_abs"]=max(checks["sign_reversal_cross_check_abs"],
                    float(np.max(abs((direct-flipped)-4*W*mu.real))))
                # r=1 regular-lattice scalar is affine in the time-direction cosine variable.
                spatial=A[:3];At=A[3]
                Ztime=1.+.5*sum(spatial)+.5*t*lam
                spacebase=sum(spatial)+.5*sum(spatial[i]*spatial[j] for i in range(3) for j in range(i+1,3))+t*t*lam+.5*t*sum(spatial)*lam
                checks["time_factor_min"]=min(checks["time_factor_min"],float(Ztime.min()))
                checks["time_affine_abs"]=max(checks["time_affine_abs"],float(np.max(abs(vals-(spacebase+At*Ztime)))))
            scale=max(1.,float(np.max(b)),float(np.max(f)));bn=b/scale;fn=f/scale
            err=max(abs(float(sum(bn**k)-sum(fn**k))) for k in range(n))
            checks["normalized_moments_below_n_abs"]=max(checks["normalized_moments_below_n_abs"],err)
            pred=4*n*(-t*(t+W)/scale)**n
            checks["first_unmatched_moment_abs"]=max(checks["first_unmatched_moment_abs"],abs(float(sum(bn**n)-sum(fn**n))-pred))
            # Compare only one momentum at a time, not integrated vacuum. One determinant component.
            sep=S+W**2+t*t*2*(1-np.cos(phases(n,1)))
            old=sum(A)+t*t*2*(1-np.cos(phases(n,1)))
            lf=logsum(f);lb=logsum(b);ls=logsum(sep);lo=logsum(old)
            rows.append(dict(n=n,probe=i,p=p.tolist(),S=S,W=W,
                mixed_to_ring_ratio=W/t,coefficient_t_squared=t*t,mixed_coefficient=t*W,
                periodic_sq=b.tolist(),antiperiodic_sq=f.tolist(),
                logdet_Bperiodic_minus_Fantiperiodic=None if lb is None or lf is None else lb-lf,
                logdet_separable_same_external_minus_Fantiperiodic=None if ls is None or lf is None else ls-lf,
                logdet_nearest_neighbor_GC174_minus_Fantiperiodic=None if lo is None or lf is None else lo-lf,
                normalized_moment_max_abs=err,
                first_unmatched_normalized_moment_pred=pred))
    return dict(checks=checks,rows=rows,t=t,r=r,probes=len(probes))

def run():
    t0=time.process_time()
    B=Bcheck();C=Ccheck();c=C["checks"]
    good=(B["rank"]==4 and B["fd_jacobian_max_abs"]<1e-8
        and B["affine_and_rotation_max_abs"]<1e-12 and B["relabel_max_abs"]<1e-12
        and B["basis_orthonormal_error"]<1e-12 and B["sum_zero_basis_error"]<1e-12
        and B["invariant_map_equal_vacuum_rank"]==0 and B["invariant_map_generic_rank"]==4
        and B["invariant_map_generic_fd_error"]<1e-8 and B["projected_ring_zero_modes"]==4
        and B["projected_ring_lowest"]>-1e-10 and B["parity_prediction_max_abs"]<1e-12
        and B["relabel_holonomy_max_abs"]<1e-12 and c["actual_GC171_spectrum_abs"]<1e-10
        and c["scalar_square_spectrum_abs"]<1e-10 and c["edge_mixed_form_abs"]<1e-10
        and c["normalized_moments_below_n_abs"]<1e-11 and c["first_unmatched_moment_abs"]<1e-11
        and c["euclidean_min"]>-1e-10 and c["time_factor_min"]>0 and c["time_affine_abs"]<1e-10
        and c["sign_reversal_cross_check_abs"]<1e-10)
    return dict(study="EX-GC174B/C",kind="EXPLORATORY desk rank, transport and flat operator identities; no production",
        check_pass=bool(good),B=B,C=C,platform=platform.platform(),python=platform.python_version(),
        numpy=np.__version__,scipy=scipy.__version__,GC171_source="src/exgc171.py, consistent frame reading of exgc171_a2.py",
        worker_processes=1,process_cpu_seconds=time.process_time()-t0)

if __name__=="__main__":
    r=run()
    output=Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/"results/EX-GC174/EX-GC174BC_desk.json"
    output.parent.mkdir(parents=True,exist_ok=True)
    output.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print(json.dumps({k:v for k,v in r["B"].items() if k not in ("loop_rows",)},indent=2))
    print(json.dumps(r["C"]["checks"],indent=2))
    for row in r["C"]["rows"]:
        if row["n"]==8 and row["probe"] in (1,2,3,4):
            print("n8/probe",row["probe"],"W/t",row["mixed_to_ring_ratio"],
                "matched twist residual",row["logdet_Bperiodic_minus_Fantiperiodic"],
                "separable",row["logdet_separable_same_external_minus_Fantiperiodic"],
                "nearest-neighbor",row["logdet_nearest_neighbor_GC174_minus_Fantiperiodic"])
    print("PASS exact identity checks:",r["check_pass"],"CPU seconds:",r["process_cpu_seconds"])
    sys.exit(0 if r["check_pass"] else 1)
