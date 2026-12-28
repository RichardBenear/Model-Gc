"""EX-GC227 Stage-0 development checks (design note spec/EX-GC227_plan.md).  CVM, our construction.
Dirac-Kahler fermion on random 4-spheres (points on S^4, Delaunay = convex hull, flat chord simplices).
Two Hodge-star rules: 'voronoi' (circumcentric dual / primal, diagonal) and 'whitney' (Galerkin mass matrices).
ln det(D + m) = sum_{k=0..3} S_k + ln m^2,  S_k = ln det(m^2 M_k + d_k^T M_{k+1} d_k) - ln det M_k - (r_{k-1} + h_k) ln m^2.
python src/exgc227_dev.py identity | noise <voronoi|whitney> <n> <networks> <first seed>"""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS'): os.environ[k]='1'
import itertools, math, sys, time
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
from scipy.spatial import ConvexHull
def build(n, seed):
    r=np.random.default_rng([227,n,seed]); X=r.normal(size=(n,5)); X/=np.linalg.norm(X,axis=1)[:,None]
    R=(3*n/(8*math.pi**2))**.25; X*=R   # sphere volume ~ n (smooth); chord polytope slightly smaller
    T=np.sort(ConvexHull(X).simplices,1)
    faces=[{} for _ in range(5)]
    for k in range(5):
        for c in itertools.combinations(range(5),k+1):
            for s in map(tuple,T[:,c]): faces[k].setdefault(s,len(faces[k]))
    return X,T,faces
def cc(P):
    p0=P[0]; A=P[1:]-p0
    if len(A)==0: return p0
    G=A@A.T; a=np.linalg.solve(2*G,(A*A).sum(1)); return p0+a@A
def vol(P):
    A=P[1:]-P[0]
    if len(A)==0: return 1.
    return math.sqrt(max(np.linalg.det(A@A.T),0))/math.factorial(len(A))
def hodge(X,T,faces):
    prim=[np.zeros(len(f)) for f in faces]; dual=[np.zeros(len(f)) for f in faces]
    for k in range(5):
        for s,i in faces[k].items(): prim[k][i]=vol(X[list(s)])
    for t in T:
        C={}
        for k in range(5):
            for c in itertools.combinations(t,k+1): C[c]=cc(X[list(c)])
        for k in range(5):
            for c in itertools.combinations(t,k+1):
                rest=[v for v in t if v not in c]; tot=0.
                for perm in itertools.permutations(rest):
                    cur=c; val=1.
                    for v in perm:
                        nxt=tuple(sorted(cur+(v,))); dv=C[nxt]-C[cur]; L=np.linalg.norm(dv)
                        # sign: same side of aff(cur) as v within aff(nxt)
                        w=X[v]-C[cur]; sgn=1. if dv@w>=0 else -1.
                        val*=sgn*L; cur=nxt
                    tot+=val
                dual[k][faces[k][c]]+=tot/math.factorial(4-k)
    return prim,dual
def bnd(faces):
    D=[]
    for k in range(4):
        rows=[];cols=[];vals=[]
        for s,i in faces[k+1].items():
            for j in range(k+2):
                f=s[:j]+s[j+1:]; rows.append(i); cols.append(faces[k][f]); vals.append((-1)**j)
        D.append(sp.csr_matrix((vals,(rows,cols)),shape=(len(faces[k+1]),len(faces[k]))))
    return D
def logdets(prim,dual,D,ms):
    st=[dual[k]/prim[k] for k in range(5)]; out=[]
    for k in range(5):
        S=sp.diags(st[k]); A=sp.csr_matrix((len(st[k]),)*2)
        if k<4: A=A+D[k].T@sp.diags(st[k+1])@D[k]
        if k>0: A=A+S@D[k-1]@sp.diags(1/st[k-1])@D[k-1].T@S
        row=[]
        for m in ms:
            lu=sl.splu((A+m*m*S).tocsc()); u=lu.U.diagonal(); row.append(np.log(np.abs(u)).sum()-np.log(st[k]).sum())
        out.append(row)
    return np.array(out)
from sksparse.cholmod import cho_factor
import time
def dk_A(st,D,m,h=(1,0,0,0,1)):
    n=[len(s) for s in st]; r=[]; tot=0.; prev=0
    for k in range(4):
        A=(m*m*sp.diags(st[k])+D[k].T@sp.diags(st[k+1])@D[k]).tocsc()
        ld=cho_factor(A).logdet(); rk=n[k]-prev-h[k]
        S=ld-np.log(st[k]).sum()-(prev+h[k])*math.log(m*m); r.append(S); tot+=S; prev=rk
    return tot+0.5*sum(h)*math.log(m*m), r
def direct(st,D,m):
    tot=0.
    for k in range(5):
        A=np.zeros((len(st[k]),)*2)
        if k<4: A+= (D[k].T@sp.diags(st[k+1])@D[k]).toarray()
        if k>0: A+= (sp.diags(st[k])@D[k-1]@sp.diags(1/st[k-1])@D[k-1].T@sp.diags(st[k])).toarray()
        s=np.sqrt(st[k]); B=A/np.outer(s,s); tot+=0.5*np.linalg.slogdet(B+m*m*np.eye(len(B)))[1]
    return tot
def whitney(X,T,faces):
    N=[len(f) for f in faces]; rows=[[] for _ in range(5)]; cols=[[] for _ in range(5)]; vals=[[] for _ in range(5)]; vol=0.
    for t in T:
        P=X[list(t)]; A=(P[1:]-P[0]); G0=A@A.T; V=math.sqrt(np.linalg.det(G0))/24; vol+=V
        # barycentric gradients in the simplex plane: grad l_i for i=1..4 = rows of (A^+)^T
        Gi=np.linalg.inv(G0); Gr=np.zeros((5,5)); Gr[1:,1:]=Gi; Gr[0,1:]=-Gi.sum(0); Gr[1:,0]=-Gi.sum(1); Gr[0,0]=Gi.sum()
        I=lambda a,b: V*(1+(a==b))/30
        for k in range(5):
            subs=list(itertools.combinations(range(5),k+1)); ids=[faces[k][tuple(t[list(s)])] for s in subs]
            if k==4: rows[4].append(ids[0]); cols[4].append(ids[0]); vals[4].append(1/V); continue
            for a,s in enumerate(subs):
                for b,u in enumerate(subs):
                    v=0.
                    for i in range(k+1):
                        si=[x for j,x in enumerate(s) if j!=i]
                        for j in range(k+1):
                            uj=[x for jj,x in enumerate(u) if jj!=j]
                            g=np.linalg.det(Gr[np.ix_(si,uj)]) if k>0 else 1.
                            v+=(-1)**(i+j)*I(s[i],u[j])*g
                    rows[k].append(ids[a]); cols[k].append(ids[b]); vals[k].append(v*math.factorial(k)**2)
    M=[sp.csc_matrix((vals[k],(rows[k],cols[k])),shape=(N[k],N[k])) for k in range(5)]
    return M,vol
def dkW(M,D,m,h=(1,0,0,0,1)):
    n=[x.shape[0] for x in M]; prev=0; r=[]; g=[]
    for k in range(4):
        A=(m*m*M[k]+D[k].T@M[k+1]@D[k]).tocsc(); lm=cho_factor(M[k].tocsc()).logdet(); S=cho_factor(A).logdet()-lm-(prev+h[k])*math.log(m*m)
        r.append(S); g.append(lm); prev=n[k]-prev-h[k]
    return sum(r)+math.log(m*m), r, g
def direct_w(M,D,m):
    tot=0.
    for k in range(5):
        Mi=M[k].toarray(); A=np.zeros_like(Mi)
        if k<4: A+=(D[k].T@M[k+1]@D[k]).toarray()
        if k>0: A+=(M[k]@D[k-1]).toarray()@np.linalg.inv(M[k-1].toarray())@(D[k-1].T@M[k]).toarray()
        tot+=.5*(np.linalg.slogdet(A+m*m*Mi)[1]-np.linalg.slogdet(Mi)[1])
    return tot

def noise(rule, n, N, s0):
    out = []
    for s in range(s0, s0 + N):
        X, T, f = build(n, s); D = bnd(f); t = time.process_time()
        if rule == 'voronoi':
            prim, dual = hodge(X, T, f); st = [np.maximum(np.abs(dual[k] / prim[k]), 1e-12) for k in range(5)]; W, r = dk_A(st, D, .6); g = [np.log(st[k]).sum() for k in range(4)]; vol = prim[4].sum()
        else:
            M, vol = whitney(X, T, f); W, r, g = dkW(M, D, .6)
        out.append([W, *r, *g, vol, *[len(x) for x in f]]); print(s, 'W %.2f' % W, 'cpu %.1f s' % (time.process_time() - t), flush=True)
    return np.array(out)


if __name__ == '__main__':
    import json
    if sys.argv[1] == 'identity':
        X, T, f = build(96, 0); D = bnd(f); rng = np.random.default_rng(1); st = [rng.uniform(.5, 2, len(x)) for x in f]
        M, _ = whitney(X, T, f); print(json.dumps(dict(voronoi_random_stars=[dk_A(st, D, .6)[0], direct(st, D, .6)], whitney=[dkW(M, D, .6)[0], direct_w(M, D, .6)])))
    else:
        rule, n, N, s0 = sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]); np.save(f'/tmp/exgc227_{rule}_{n}_{s0}.npy', noise(rule, n, N, s0))
