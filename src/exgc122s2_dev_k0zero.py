# EX-GC122 Stage 2 DEVELOPMENT script (not scored; run before the go-ahead, disclosed in spec/EX-GC122_stage2_plan.md). Outputs in results/EX-GC122/stage2/dev/.
import os
import sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exgc122b_nb import build
T, N = 64, 8000
for k0 in (4.0, 2.0, 0.0):
    g = build(T, 4*N, N, 3.0, 1.46, 0.002, N, 4242)
    g.grow_window(N, T//2 - 10, T//2 + 9)
    g.k0 = k0
    for i in range(6000):
        g.run(N)
        if i % 10 == 9: g.k3 += 2*0.002*(g.N3 - N)
    p = np.array(g.n31); 
    print("k0", k0, "N0/N3", round(g.N0/g.N3, 4), "k3", round(g.k3, 3), "profile max", p.max(), "slices>5%max", int((p > 0.05*p.max()).sum()), "min", p.min(), flush=True)
    print("   ", p.tolist())
