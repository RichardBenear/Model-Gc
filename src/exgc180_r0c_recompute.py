"""EX-GC180 R0c recompute through a different route: the quadratic form of src/exgc132_score.make_form (10-tensor
extension, projection inside the form) evaluated at a time-like momentum on the 4x4 metric perturbations, instead of
the 8x8 matrix contractions of src/exgc180_r0c.py. Shares the GC132 records and S.kern.
python src/exgc180_r0c_recompute.py -> results/EX-GC180/EX-GC180_R0c_recompute.json"""
import sys, json
from pathlib import Path
sys.path.insert(0, 'src')
import numpy as np
import exgc132_score as S
def Eh(i, j):
    e = np.zeros((4, 4)); e[i, j] = e[j, i] = 1.0; return e
LAPSE = Eh(3, 3); SCALE = Eh(0, 0) + Eh(1, 1) + Eh(2, 2); YZ = (Eh(1, 2)) / np.sqrt(2)
pt, px = np.array([0, 0, 0, 1.0]), np.array([1.0, 0, 0, 0])
rec = json.loads(Path('results/EX-GC180/EX-GC180_R0c.json').read_text()); out = {}
def one(w):
    S.weights = lambda: w; f = S.make_form(S.coeffs(1.0, 20)); n = f(px, YZ, YZ)
    return dict(NN=f(pt, LAPSE, LAPSE) / n, Na=f(pt, LAPSE, SCALE) / n, aa=f(pt, SCALE, SCALE) / n)
for m in (0.1, 0.6):
    r = one([(m, 1.0)]); p = rec['per_flavour'][f's1.0_L20_m{m:g}']
    out[f'flavour_m{m}'] = dict(**r, max_abs_diff=max(abs(r[k] - p[k]) for k in r))
for name, v in rec['ladders'].items():
    if 'weights' not in v: continue
    r = one([tuple(x) for x in v['weights']]); out[name] = dict(**r, max_abs_diff=max(abs(r[k] - v[k]) for k in r))
Path('results/EX-GC180/EX-GC180_R0c_recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))
