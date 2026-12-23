"""EX-GC172 recomputation (reduced pre-scoring to stay under the 1.0 core-h cap): per-flavour lapse stiffness on the
unmapped grid (a = 0) at L = 24 for m = 0.7071 and 1.0 (n = 4 boson and fermion-tower values), compared with the mapped
(a = 0.9) records. Shares the GC106 engine pieces; only the quadrature differs. Our construction."""
import json, sys
from multiprocessing import Pool
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc172 as G
MS = (0.707106781187, 1.0)
if __name__ == '__main__':
    with Pool(2) as p: rs = p.map(G.job, [(m, 24, 0.0) for m in MS])
    out = {}
    for r in rs:
        ref = json.loads((G.REC / G.name(r['m'], 24, 0.9)).read_text())
        d0 = (r['x']['Pi'] - r['uni']['Pi']) / G.Q ** 2; d9 = (ref['x']['Pi'] - ref['uni']['Pi']) / G.Q ** 2
        out[f"{r['m']:.4f}"] = dict(D_a0=d0, D_a09=d9, rel=abs(d0 / d9 - 1), uni_rel=abs(r['uni']['Pi'] / ref['uni']['Pi'] - 1), cpu_s=r['cpu_s'])
    (G.OUT / 'EX-GC172_recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))
