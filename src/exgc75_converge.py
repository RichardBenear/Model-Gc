"""EX-GC75 reading (post hoc, added after C3 failed at h = 0.15): continue the rest-state optimisation 700 more iterations
and report how E2/E4 (hence the stress fraction) moves. Not a registered part. EXPLORATORY."""
import json, sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc75 as X, exgc26e1 as e1, exgc26a2_qualify as a2, exgc26a_skyrmion as ref
e1.load(); a2.evaluate = lambda G_, q, mode=0: e1.evaluate(G_, q); out = {}
for h in (0.2, 0.15):
    G = ref.Grid(h, X.L_M); p = np.load(X.restpath(h)); t0 = time.process_time(); rows = []
    for k in range(7):
        p, info = a2.optimize(G, p, 0, 100); rows.append(dict(extra_iter=100 * (k + 1), E2=info['E2'], E4=info['E4'], E=info['E'], Pi=(info['E4'] - info['E2']) / info['E'], pg=info['projected_gradient_max']))
        print(h, rows[-1], flush=True)
    out[f'h{h:g}'] = dict(rows=rows, cpu_s=time.process_time() - t0)
X.save('converge', out)
