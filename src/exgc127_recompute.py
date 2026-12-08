"""EX-GC127 separate recompute: reads only raw records. Different path from the scorer: per-flavour 3x3 kernels written
entry by entry (pair-sum identities spelled out), uniform part from (a, b) written out by hand, number = volume imposed by
eliminating pp (not nn), and the GR control solved in closed form (gamma = 1, nn = tt; G_clock from -2AC - C^2 algebra).
Shared dependencies: raw records, the response engine. CVM, our construction."""
import json
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; R7 = ROOT / 'results/EX-GC127/records'; R4 = ROOT / 'results/EX-GC124/records'
L = 28; Q = 0.005; QH = 4 * np.sin(Q / 2) ** 2; s2 = np.sqrt(2)
phys = [0.05, 0.10, 0.15]; pv = [0.20, 0.25, 0.30]
V = np.vander(np.array(pv) ** 2, 3, increasing=True).T                     # rows m^0, m^2, m^4 (scale-invariant weights)
rhs = -np.array([3.0, sum(m ** 2 for m in phys), sum(m ** 4 for m in phys)]); wpv = np.linalg.solve(V, rhs)
W = list(zip(phys, [1.0] * 3)) + list(zip(pv, wpv))
P = lambda d, f: json.load(open(d / f))['resp']['Pi']
F0 = 0.0; Kq = np.zeros((3, 3)); U = np.zeros((3, 3)); Ktt124 = 0.0
for m, w in W:
    t = lambda lab: P(R7, f'st_m{m:.6f}_L{L}_Q{Q:.6f}_{lab}.json')
    tt, nn, pp = t('tt'), t('nn'), t('pp')
    k = np.array([[tt, (t('tt+nn') - tt - nn) / 2, (t('tt+pp') - tt - pp) / 2],
                  [0, nn, (t('nn+pp') - nn - pp) / 2], [0, 0, pp]]); k = np.triu(k) + np.triu(k, 1).T
    a = P(R4, f'uni_m{m:.6f}_L{L}_Q0.000000_xx.json'); b = (P(R4, f'uni_m{m:.6f}_L{L}_Q0.000000_xxyy.json') - 2 * a) / 2
    # unit tensors: tt = e_t, nn = e_x, pp = (e_y + e_z)/sqrt2 ; Q_u = a sum h^2 + b sum_{mu!=nu} h_mu h_nu
    u = np.array([[a, b, s2 * b], [b, a, s2 * b], [s2 * b, s2 * b, a + b]])
    Kq += w * k; U += w * u
    F0 += w * (P(R4, f'tim_m{m:.6f}_L{L}_Q{Q:.6f}_xy.json') - P(R4, f'uni_m{m:.6f}_L{L}_Q0.000000_xy.json')) / 2 / QH
K = (Kq - U) / QH
# eliminate pp = -(tt + nn)/sqrt2 ; variables (A = tt, B = nn); source on A
T = np.array([[1.0, 0], [0, 1.0], [-1 / s2, -1 / s2]]); M = T.T @ K @ T; A, B = np.linalg.solve(2 * M, [-1.0, 0])
C = -(A + B) / 2                                                           # h_yy = pp/sqrt2 = -(A + B)/2
# GR control in closed form: Q = 2 F0 q^-2 L_FP = 2 F0 (-2 A C - C^2) with C = -(A+B)/2 ; stationarity gives C = -A, B = A,
# and d/dA: 2F0(-2C) ... solve numerically the 2x2 for the same source as a check of the closed form
def Lfp(A, B): C = -(A + B) / 2; return 2 * F0 * (-2 * A * C - C * C)
H = np.array([[Lfp(1, 0), (Lfp(1, 1) - Lfp(1, 0) - Lfp(0, 1)) / 2], [0, Lfp(0, 1)]]); H[1, 0] = H[0, 1]
Ac, Bc = np.linalg.solve(2 * H, [-1.0, 0])
Kr = Kq; Mr = T.T @ Kr @ T; Ar, Br = np.linalg.solve(2 * Mr, [-1.0, 0])
v = np.array([-3.0, 1, s2]); v /= np.linalg.norm(v)
out = dict(F0=F0, A=A, B=B, C=C, gamma=-C / A, nn_over_tt=B / A, control=dict(A=Ac, B=Bc, gamma=(Ac + Bc) / 2 / Ac, nn_over_tt=Bc / Ac),
           G_ratio=A / Ac, raw_A_over_LNO=Ar * QH / A, uniform_cs=v @ U @ v, q2_cs=QH * (v @ K @ v))
(ROOT / 'results/EX-GC127/EX-GC127_recompute.json').write_text(json.dumps(out, indent=1, default=float))
print(json.dumps(out, indent=1, default=float))
