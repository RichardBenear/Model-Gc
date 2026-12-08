# EX-GC122 Stage 2 DEVELOPMENT script (not scored; run before the go-ahead, disclosed in spec/EX-GC122_stage2_plan.md). Outputs in results/EX-GC122/stage2/dev/.
import os
import sys, time, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exgc122b_nb import build
from exgc122s2_dk import complex_from, laplacians, logdet
T, N, sw, nmov = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
MS = [0.2, 0.4, 0.7, 1.0, 1.5]
g = build(T, 4*N, N, 3.0, 1.46, 0.002, N, 777)
g.grow_window(N, T//2 - 10, T//2 + 9)
for i in range(sw):
    g.run(N); 
    if i % 10 == 9: g.k3 += 2*0.002*(g.N3 - N)
g.k0 = 4.0
for i in range(sw):
    g.run(N)
    if i % 10 == 9: g.k3 += 2*0.002*(g.N3 - N)
def snap():
    return np.array([g.tv[t] for t in g.tlist[:g.N3]])
def F(tv):
    c = complex_from(tv); L = laplacians(c)
    f = [logdet(L[1], m*m) + logdet(L[3], m*m) for m in MS]
    return f, c
tv = snap(); f0, c0 = F(tv)
rec = []
t0 = time.time()
while len(rec) < nmov:
    # space moves out by some sweeps-worth of random steps for decorrelation
    g.run(2000)
    a0 = g.acc[:, 1].copy()
    tvb = snap(); fb, cb = F(tvb)
    while True:
        g.step()
        d = g.acc[:, 1] - a0
        if d.sum() > 0:
            break
    mt = int(np.argmax(d))
    tva = snap(); fa, ca = F(tva)
    rec.append(dict(mt=mt, dN0=int(ca["n"][0]-cb["n"][0]), dN3=int(ca["n"][3]-cb["n"][3]),
                    dq2=float((ca["qe"]**2).sum()-(cb["qe"]**2).sum()), dn2=float((ca["nv"]**2).sum()-(cb["nv"]**2).sum()),
                    dF=[a-b for a, b in zip(fa, fb)]))
json.dump(dict(MS=MS, T=T, N=N, rec=rec, t=time.time()-t0), open(f"moves_{N}.json", "w"))
print("done", len(rec), time.time()-t0)
