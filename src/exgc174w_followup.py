"""EX-GC174W exploratory sign attribution after initial recorded controls.
Run python src/exgc174w_followup.py [output.json].
"""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
import json,sys,time
from pathlib import Path
import numpy as np
from exgc174w import geom, operators, log_b, ID, SW, T
ROOT=Path(__file__).resolve().parents[1]
def nonbridge(ed,n,j):
    u,v=ed[j]; adj=[[] for _ in range(n)]
    for k,(a,b) in enumerate(ed):
        if k!=j:adj[a].append(b);adj[b].append(a)
    seen={u};stack=[u]
    while stack:
        a=stack.pop()
        for x in adj[a]:
            if x not in seen:seen.add(x);stack.append(x)
    return v in seen
def graph_log(W,repeat):
    # Auxiliary positive graph log test using the already supplied positive tR.
    # This is not the squared Wilson-ring operator or a regulator field.
    ev=np.linalg.eigvalsh(W)
    return .5*repeat*sum(float(np.log(ev+T*(1-np.cos((2*np.pi*j+np.pi)/4))).sum()) for j in range(4))
def run():
    start=time.process_time();old=json.loads((ROOT/'results/EX-GC174/EX-GC174W_desk.json').read_text())
    out=[]
    for r in old['samples']:
        points=r["points"];rng,X,tri,S,V,ctr,cc,ed,a,no,ids,closed,closure=geom(points)
        initial=tuple(r["action"]["defect_edge"]); j0=ed.index(initial)
        j1=next(j for j,(u,v) in enumerate(ed) if closed[u] and closed[v] and nonbridge(ed,len(S),j))
        d=np.array([np.linalg.norm(cc[v]-cc[u]) for u,v in ed]);alt=np.median(d)/d
        C,W=operators(V,ed,a,no);_,Wd=operators(V,ed,a,no,alt=alt)
        base=dict(full=log_b(C,W,np.pi,repeat=4)["half_logdet"],
            symmetric_ring_only=log_b(np.zeros_like(C),W,np.pi,repeat=4)["half_logdet"],
            alternative_distance_W=log_b(C,Wd,np.pi,repeat=4)["half_logdet"],positive_graph=graph_log(W,4))
        cases={}
        for label,j in (("initial",j0),("complete_star",j1)):
            ps=[ID.copy() for _ in ed];ps[j]=SW.copy()
            cc1,w1=operators(V,ed,a,no,ps);_,wd1=operators(V,ed,a,no,ps,alt=alt)
            val=dict(full=log_b(cc1,w1,np.pi)["half_logdet"],
                symmetric_ring_only=log_b(np.zeros_like(cc1),w1,np.pi)["half_logdet"],
                alternative_distance_W=log_b(cc1,wd1,np.pi)["half_logdet"],positive_graph=graph_log(w1,1))
            cases[label]=dict(edge=list(map(int,ed[j])),complete_both=bool(closed[ed[j][0]] and closed[ed[j][1]]),
                excess={k:val[k]-base[k] for k in base})
        out.append(dict(points=points,cells=len(S),cases=cases))
    return dict(study="EX-GC174W follow-up",data=out,
        positive_graph_check=all(v["excess"]["positive_graph"]>0 for r in out for v in r["cases"].values()),
        initial_reproduction_maxerr=max(abs(r["action"]["cases"]["single_transposition"][str(np.pi)]["signed_excess_neutral"]-z["cases"]["initial"]["excess"]["full"]) for r,z in zip(old["samples"],out)),
        process_cpu_seconds=time.process_time()-start,processes=1,numerical_threads=1)
if __name__=="__main__":
    r=run()
    out=Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/"results/EX-GC174/EX-GC174W_followup.json"
    out.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print(json.dumps(r))
