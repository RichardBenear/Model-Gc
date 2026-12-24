"""EX-GC180 T1 separate recompute: TT stiffness straight from the raw GC132 records (SVD least-squares PV weights,
own symmetrisation and uniform subtraction, as in src/exgc179_recompute.py), then G, l_P and the fluctuation width by
direct numerical quadrature of the smeared Gaussian integral (not the closed form). Shared: the raw records.
  python src/exgc180_t1_recompute.py -> results/EX-GC180/EX-GC180_T1_recompute.json"""
import json
from pathlib import Path
import numpy as np
from scipy.integrate import quad
R132 = Path('results/EX-GC132/records'); BASE = np.array([0.1, 0.2, 0.3, 0.4, 0.5, 0.6])
A = np.array([[m ** e for m in BASE[3:]] for e in (0, 2, 4)]); b = -np.array([sum(m ** e for m in BASE[:3]) for e in (0, 2, 4)])
W = np.r_[np.ones(3), np.linalg.lstsq(A, b, rcond=None)[0]]
def tt(s, L):
    q = 0.01 * s; K = 0.0
    for m0, w in zip(BASE, W):
        m = m0 * s
        P = np.array(json.loads((R132 / f"ax_m{m:.6f}_L{L}_q{q:.6f}_B.json").read_text())['resp']['P'])
        if L == 28: u = json.loads((Path('results/EX-GC124/records') / f"uni_m{m:.6f}_L28_Q0.000000_xy.json").read_text())['resp']['Pi']
        else: u = json.loads((R132 / f"uni_m{m:.6f}_L{L}_q0.000000_xy.json").read_text())['resp']['Pi']
        K += w * (P[7][7] - u / 2) / q ** 2          # yz-yz entry; uniform part = c = Pi_xy / 2 for an off-diagonal unit tensor
    return K
out = {}
for s, L in ((1.0, 20), (0.5, 28)):
    a77 = tt(s, L); G = 1 / (32 * np.pi * a77); mu = 0.1 * s; R = 10 / mu
    I = quad(lambda k: 2 * np.pi ** 2 * k ** 3 * np.exp(-k * k * R * R) / (a77 * k * k), 0, np.inf)[0] / (2 * np.pi) ** 4
    out[f's={s}'] = dict(a77=a77, G=G, lP_times_mu=float(np.sqrt(G) * mu), dh_rms_at_10_over_mu=float(np.sqrt(I)))
Path('results/EX-GC180/EX-GC180_T1_recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))
