"""EX-GC179 (desk): the homogeneous (uniform-in-space, time-dependent) sector of the counted vacuum vs Einstein-Hilbert.
Part 1: GC132's O(p^2) kernel at momentum along the time axis (k = 0), through src/exgc132_score.py.
Part 2: GC129's nonlinear NI family (= a homogeneous metric in Euclidean time, rotated; det fixed), through exgc129.dW.
Normalisation: tensor (yz) k^2 coefficient, as in GC132's eps_N. CVM, our construction.
  python src/exgc179.py        -> results/EX-GC179/EX-GC179_results.json"""
import sys, json
from pathlib import Path
sys.path.insert(0, 'src')
import numpy as np
import exgc132_score as S, exgc132_stage0 as S0

def Eh(i, j):
    e = np.zeros((4, 4)); e[i, j] = e[j, i] = 1.0; return e
LAPSE = Eh(3, 3); SCALE = Eh(0, 0) + Eh(1, 1) + Eh(2, 2); YZ = S.E(1, 2)
proj = lambda h: np.array([np.sum(e * h) for e in S.ES])
vN, va = proj(LAPSE), proj(SCALE)
pt, px = np.array([0, 0, 0, 1.0]), np.array([1.0, 0, 0, 0])
out = {}
n = S0.eh_form(px, YZ, YZ)
out['EH'] = dict(NN=S0.eh_form(pt, LAPSE, LAPSE) / n, Na=S0.eh_form(pt, LAPSE, SCALE) / n, aa=S0.eh_form(pt, SCALE, SCALE) / n)
for s, L in ((1.0, 20), (0.5, 28)):
    a, b, g = S.coeffs(s, L); n = a[7, 7]
    out[f's={s}'] = dict(NN=float(vN @ b @ vN / n), Na=float(vN @ b @ va / n), aa=float(va @ b @ va / n))
import exgc129 as K
rec = K.load(); t05 = K.dW(rec, 'tt', 0.05, 12); n05 = K.dW(rec, 'NI', 0.05, 12); n6 = K.dW(rec, 'NI', 0.6, 12)
out['GC129_NI'] = dict(kappa_NI=n05 / t05, EH_kappa_NI=-1 / 3, growth=n6 / (144 * n05), EH_growth=1.04535)
o = Path('results/EX-GC179'); o.mkdir(parents=True, exist_ok=True)
(o / 'EX-GC179_results.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))
