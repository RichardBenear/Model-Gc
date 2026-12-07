# EX-GC122 Stage 2 DEVELOPMENT script (not scored; run before the go-ahead, disclosed in spec/EX-GC122_stage2_plan.md). Outputs in results/EX-GC122/stage2/dev/.
import os
import sys, time, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exgc122b_nb import build
from exgc122s2_dk import complex_from, laplacians, logdet
T, N = 64, 8000
MS = [0.2, 0.5, 1.0]
g = build(T, 4*N, N, 3.0, 1.46, 0.002, N, 999)
g.grow_window(N, T//2 - 10, T//2 + 9)
g.k0 = 0.0
for i in range(6000):
    g.run(N)
    if i % 10 == 9: g.k3 += 2*0.002*(g.N3 - N)
out = []
t0 = time.time()
for s in range(80):
    g.run(100*N)
    tv = np.array([g.tv[t] for t in g.tlist[:g.N3]])
    c = complex_from(tv); L = laplacians(c)
    f = [logdet(L[1], m*m) + logdet(L[3], m*m) for m in MS]
    out.append(dict(N0=int(g.N0), N3=int(g.N3), n31=[int(x) for x in g.n31], F=f, q2=float((c["qe"]**2).sum())))
json.dump(dict(MS=MS, out=out, t=time.time()-t0), open("irpilot.json", "w"))
print("done", time.time()-t0)
