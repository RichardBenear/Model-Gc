"""Independent incidence calculation, DOP853 check and GC216 scoring."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["MKL_NUM_THREADS"] = "1"
import json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import svdvals

P=Path(__file__).resolve().parents[1]/"results/EX-GC216"


def verify(graph,row,test):
    assert graph["seed"]==row["seed"]
    n=graph["n"]
    i,j=np.array(graph["edges"]).T
    D=np.zeros((len(i),n))
    D[np.arange(len(i)),i]=1
    D[np.arange(len(i)),j]=-1
    D*=np.sqrt(n/(2*len(i)))
    gap=svdvals(D)[-2]**2
    rng=np.random.default_rng(216000+graph["seed"])
    e=rng.random(n)-.5
    e-=e.mean()
    z=np.exp(1j*(rng.random(n)-.5)*.1)
    h=np.linalg.norm(D@z)**2
    errors=[]
    margins=[]
    for k,g in enumerate((2,8,32),1):
        factor=(h+np.var(e)*n/(2*g))/gap
        a=row["arms"][k]
        errors.append(abs(np.sqrt(max(0,1-factor/n))-a["bound"]))
        assert (factor<1)==a["no_slip"] and a["min_R"]>=a["bound"]-1e-9
        margins.append(float(factor))
    diffs=[]
    if test:
        for k,g in [(2,8),(3,32)]:
            def fun(t,u):
                return -1j*(D.T@(D@u)+(e+g*(abs(u)**2-1))*u)
            ref=solve_ivp(fun,(0,2),z,method="DOP853",rtol=1e-12,atol=1e-13)
            assert ref.success
            a=np.array(row["early"])[:,k]
            diffs.append(float(abs(ref.y[:,-1]-a[:,0]-1j*a[:,1]).max()))
    return dict(seed=row["seed"],bound_error=float(max(errors)),ratios=margins,adaptive_errors=diffs)


def stats(rows):
    both=lambda a:min(a["late_R"],a["late_phase"])>=.95
    summary=[]
    for k in range(8):
        a=[r["arms"][k] for r in rows]
        summary.append(dict(start=a[0]["start"],g=a[0]["g"],
            median_R=float(np.median([x["late_R"] for x in a])),
            median_phase=float(np.median([x["late_phase"] for x in a])),
            both=sum(map(both,a)),min_R=min(x["min_R"] for x in a),
            bound_min=min(x["bound"] or 0 for x in a) if k%4 else None,
            certified=sum((x["bound"] or 0)>=.95 for x in a),
            no_slip=sum(bool(x["no_slip"]) for x in a)))
    gains=[r["arms"][2]["late_R"]-r["arms"][0]["late_R"] for r in rows]
    return dict(arms=summary,gains=sum(v>=.05 for v in gains),median_gain=float(np.median(gains)),
        uncoupled=sum(r["uncoupled_late"][0]<.5 for r in rows),
        uncoupled_median=float(np.median([r["uncoupled_late"][0] for r in rows])),
        errors={k:max(r[k] for r in rows) for k in ("energy","norm","reverse")})


def delta(a,b):
    assert all(x["seed"]==y["seed"] for x,y in zip(a,b,strict=True))
    return max(abs(x["arms"][k]["late_R"]-y["arms"][k]["late_R"])
               for x,y in zip(a,b) for k in range(4))


if __name__=="__main__":
    graphs=json.loads((P.parent/"EX-GC214/results.json").read_text())
    run=json.loads((P/"runs.json").read_text())
    R,H=run["rows"],run["half"]
    F=json.loads((P/"refinement.json").read_text())
    assert len(R)==len(F)==24 and H==F[::8]
    checks=[verify(g,r,i%8==0) for i,(g,r) in enumerate(zip(graphs,R,strict=True))]
    b=max(c["bound_error"] for c in checks)
    ad=max(x for c in checks for x in c["adaptive_errors"])
    s=stats(R)
    f=stats(F)
    err=stats(R+H)["errors"]
    a=s["arms"]
    scores=dict(A=a[3]["certified"]>=20 and a[3]["no_slip"]>=12 and a[3]["min_R"]>.95,
        B=s["gains"]>=18 and a[2]["both"]>=20 and s["uncoupled"]>=20,
        C=a[6]["both"]<6,D_energy=err["energy"]<.001,D_norm=err["norm"]<1e-9,
        D_reverse=err["reverse"]<1e-8,D_half=delta(R[::8],H)<.01,
        D_adaptive=ad<.003,D_bound=b<1e-10)
    output=dict(scores=scores,main=s,refined=f,half_delta=delta(R[::8],H),
                refined_delta=delta(R,F),max_bound_error=b,max_adaptive_error=ad,checks=checks)
    (P/"scores.json").write_text(json.dumps(output,indent=1)+"\n")
    print(scores,s,delta(R[::8],H),delta(R,F),b,ad)
    print("refined",f["errors"],f["gains"],[(v["both"],v["median_R"]) for v in f["arms"]])
