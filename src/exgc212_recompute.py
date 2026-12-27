"""Reconstruct spectra from independent internal sectors and score EX-GC212."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["MKL_NUM_THREADS"] = "1"
import itertools, json
from pathlib import Path
import numpy as np


out = Path(__file__).resolve().parents[1]/"results/EX-GC212"
data = json.loads((out/"observations.json").read_text())
rows = data["rows"]


def cycles(g):
    # Transport modulo 12 since six steps give -I. Check orientation separately.
    edges = [[] for _ in range(g["n"])]
    for h,(i,j,w,k) in enumerate(g["links"]):
        edges[i].append((j,k,h))
        edges[j].append((i,-k,h))
    seen = {0:(0,0)}
    stack = [0]
    rot = flip = False
    while stack:
        i = stack.pop()
        for j,k,h in edges[i]:
            x = ((seen[i][0]+k)%12,seen[i][1]^(h==g["chord"]))
            if j in seen:
                rot |= seen[j][0]!=x[0]
                flip |= seen[j][1]!=x[1]
            else:
                seen[j]=x
                stack.append(j)
    assert len(seen)==g["n"]
    return rot,flip


def sectors(g,half):
    n = g["n"]
    # S eigenvectors exp(-iq a), take positive imaginary half-turn eigenvalue.
    q = np.pi*np.array([1,5,9])/6
    Z = np.exp(-1j*np.outer(np.arange(6),q))/np.sqrt(6)
    H = np.zeros((3*n,3*n),complex)
    for i,(e,t) in enumerate(zip(g["eps"],g["t"])):
        s = slice(3*i,3*i+3)
        H[s,s] = np.diag(e-2*t*np.cos(q))
        if half:
            H[s,s] += Z.conj().T @ np.diag(g["triple"][i]*2) @ Z
    for i,j,w,k in g["links"]:
        for a in range(3):
            H[3*i+a,3*j+a] = -w*np.exp(1j*q[a]*k)
            H[3*j+a,3*i+a] = H[3*i+a,3*j+a].conjugate()
    e,v = np.linalg.eigh(H)
    prob = abs(v[:,len(e)//2].reshape(n,3))**2
    mean_t = np.array(g["t"]) @ prob.sum(1)
    current = abs(np.array(g["t"]) @ prob @ np.sin(q)/3)
    return np.repeat(e,2),current,mean_t


def triangle_check(g):
    # Independently build in bit order and restrict to eigenvalue +i
    # of the many-body half-turn, including the fermionic permutation sign.
    states = [i for i in range(2**18) if i.bit_count()==3]
    ids = {s:i for i,s in enumerate(states)}
    H = np.zeros((len(states),)*2)
    P = np.zeros((len(states),len(states)//2),complex)
    edges = []
    for i,j,w,k in g["links"]:
        for a in range(6):
            edges.append((6*j+a,6*i+(a+k)%6,-w*(-1)**((a+k)//6)))
    for a in range(18):
        edges.append((a,a//6*6+(a+1)%6,-g["t"][a//6]*(-1)**(a%6==5)))
    h = 0
    for u,s in enumerate(states):
        occ = [i for i in range(18) if s>>i & 1]
        dest = [i//6*6+(i+3)%6 for i in occ]
        sign = (-1)**(sum(i%6>=3 for i in occ)+sum(x>y for x,y in itertools.combinations(dest,2)))
        v = ids[sum(1<<i for i in dest)]
        if v>u:
            P[u,h],P[v,h] = 1/np.sqrt(2),-1j*sign/np.sqrt(2)
            h+=1
        H[u,u] = sum(g["eps"][i//6]+g["triple"][i//6][i%3]+
                     int(i//6*6+(i+1)%6 in occ) for i in occ)
        for i,j,w in edges:
            if (i in occ)!=(j in occ):
                a,b = sorted((i,j))
                H[u,ids[s^(1<<i)^(1<<j)]] = w*(-1)**sum(a<x<b for x in occ)
    assert h==P.shape[1]
    M = P.conj().T@H@P
    assert abs(H@P-P@M).max()<1e-10
    return np.linalg.eigvalsh(M)[:2]


def main():
    errors,raw,weighted,frame = [],[],[],[]
    for r in rows:
        for key in ("A","B"):
            e,j,t = sectors(r["graph"],key=="B")
            errors.append(max(max(abs(e-r[key]["one_body_levels"])),abs(j-r[key]["currents"][1])))
            if key=="A":
                raw.append(min(abs(j-a/3) for a in (1,2)))
                weighted.append(min(abs(j/t-a/6) for a in (1,2)))
        frame.append(max(abs(np.array(r["B"][k])-r["frames"][k]).max()
                         for k in ("one_body_levels","currents")))
    counts = {key:sum(r[key]["gap"]>1e-8 for r in rows) for key in ("reflected","full")}
    rot,flip = map(sum,zip(*(cycles(r["graph"]) for r in rows)))
    d = data["defects"]
    z = data["interactions"]
    err = max(abs(np.repeat(triangle_check(data["triangle"]),2)-z["B"]["levels"]))
    assert max(errors+[err])<1e-9 and flip==36
    s = dict(A_pair=all(r["A"]["pair_error"]<1e-9 and r["A"]["isolation"]>1e-7 for r in rows),
             A_current=max(raw)<1e-8,A_loops=rot>=30,
             B_pair=all(r["B"]["pair_error"]<1e-9 and r["broken_shift"]>1e-9 for r in rows),
             B_current=sum(r["B"]["currents"][1]>.01 for r in rows)>.9*len(rows),
             C_frames=max(frame)<1e-9,C_gaps=min(counts.values())>.9*len(rows),
             D=d[1]["pair_error"]<1e-9,
             E=z["B"]["gap"]<1e-9 and z["full"]["gap"]>1e-8 and
               max(a["residual"] for a in z.values())<1e-8)
    summary = dict(scores=s,networks=len(rows),nontrivial_rotation=rot,
                   inconsistent_orientation=flip,split=counts,frame_error=max(frame),
                   sector_error=max(errors),interacting_sector_error=err,
                   raw_current_passes=sum(x<1e-8 for x in raw),
                   posthoc_weighted_error=max(weighted))
    for key in ("A","B","reflected","full"):
        summary[key] = dict(max_pair_error=max(r[key]["pair_error"] for r in rows),
                            max_comm=max(r[key]["comm"] for r in rows),
                            gap_range=np.percentile([r[key]["gap"] for r in rows],[0,50,100]).tolist())
        if key in ("A","B"):
            summary[key]["current_range"] = np.percentile(
                [r[key]["currents"][1] for r in rows],[0,50,100]).tolist()
    text = json.dumps(summary,indent=2,default=lambda x:x.item())
    print(text)
    (out/"scores.json").write_text(text+"\n")


if __name__=="__main__":
    main()
