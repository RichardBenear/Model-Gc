"""EX-GC179 separate recompute of Part 1 (and Part 2) straight from the raw GC132 / GC124 / GC129 records.
Differences from src/exgc179.py: PV weights by SVD least squares (not exgc132_score.weights); kernel assembled here
from the raw 'P' matrices (no exgc132_score.kern/coeffs); uniform subtraction rebuilt from the three invariants with
explicit 4x4 tensors; EH reference from the closed form of the quadratic EH action (not exgc132_stage0.eh_form);
Part 2 sums flavour by flavour from the raw W lists. Shared: the raw records, the 8-tensor basis convention of GC132.
  python src/exgc179_recompute.py -> results/EX-GC179/EX-GC179_recompute.json"""
import json
from pathlib import Path
import numpy as np
R132, R124, R129 = Path('results/EX-GC132/records'), Path('results/EX-GC124/records'), Path('results/EX-GC129/records')
BASE = np.array([0.1, 0.2, 0.3, 0.4, 0.5, 0.6])

def E(i, j):
    e = np.zeros((4, 4)); e[i, j] = e[j, i] = 1.0; return e / np.linalg.norm(e)
X, Y, Z, T = 0, 1, 2, 3
ES = [E(T, T), E(X, T), E(X, X), (E(Y, Y) + E(Z, Z)) / np.sqrt(2), E(Y, T), E(X, Y), (E(Y, Y) - E(Z, Z)) / np.sqrt(2), E(Y, Z)]

def pv_weights():
    A = np.array([[m ** e for m in BASE[3:]] for e in (0, 2, 4)]); b = -np.array([sum(m ** e for m in BASE[:3]) for e in (0, 2, 4)])
    w = np.linalg.lstsq(A, b, rcond=None)[0]; return np.r_[np.ones(3), w]

def sym(P):
    P = np.array(P, float); return np.where(np.abs(P) >= np.abs(P.T), P, P.T)  # records fill one triangle of off-diagonal pairs

def uniform(m, L):
    if L == 28: g = lambda k: json.loads((R124 / f"uni_m{m:.6f}_L28_Q0.000000_{k}.json").read_text())['resp']['Pi']
    else: g = lambda k: json.loads((R132 / f"uni_m{m:.6f}_L{L}_q0.000000_{k}.json").read_text())['resp']['Pi']
    a = g('xx'); b = (g('xxyy') - 2 * a) / 2; c = g('xy') / 2
    def B(e, f):   # constant-metric (q = 0) quadratic form from its three cubic invariants
        s = a * np.sum(np.diag(e) * np.diag(f)) + b * (np.sum(np.diag(e)) * np.sum(np.diag(f)) - np.sum(np.diag(e) * np.diag(f)))
        return s + c * (np.sum(e * f) - np.sum(np.diag(e) * np.diag(f)))
    return np.array([[B(e, f) for f in ES] for e in ES])

def kernel(s, L):
    q = 0.01 * s; K = 0
    for m0, w in zip(BASE, pv_weights()):
        m = m0 * s; r = json.loads((R132 / f"ax_m{m:.6f}_L{L}_q{q:.6f}_B.json").read_text())
        K = K + w * (sym(r['resp']['P']) - uniform(m, L)) / q ** 2
    return K                                   # = beta (Q^2 coefficient) at p along t

coord = lambda h: np.array([np.sum(e * h) for e in ES])
lapse = coord(np.diag([0, 0, 0, 1.0])); scale = coord(np.diag([1.0, 1, 1, 0]))
# EH quadratic action (kappa-normalised): L2 = 1/2 dh_ab dh_ab - dh_a^ab dh^c_cb + dh^ab_b d_a h - 1/2 dh dh (Euclidean, delta metric).
def eh(p, h1, h2):
    p = np.asarray(p, float); t1, t2 = np.trace(h1), np.trace(h2); v1, v2 = h1 @ p, h2 @ p
    return 0.5 * (p @ p) * np.sum(h1 * h2) - v1 @ v2 + 0.5 * (t2 * (p @ v1) + t1 * (p @ v2)) - 0.5 * (p @ p) * t1 * t2
pt, px = [0, 0, 0, 1.0], [1.0, 0, 0, 0]; H = lambda v: sum(c * e for c, e in zip(v, ES))
nE = eh(px, ES[7], ES[7]); out = dict(EH=dict(NN=eh(pt, H(lapse), H(lapse)) / nE, Na=eh(pt, H(lapse), H(scale)) / nE, aa=eh(pt, H(scale), H(scale)) / nE))
for s, L in ((1.0, 20), (0.5, 28)):
    b = kernel(s, L); n = b[7, 7]     # yz is unchanged by x <-> t, so its Q^2 coefficient = the k^2 coefficient
    out[f's={s}'] = dict(NN=float(lapse @ b @ lapse / n), Na=float(lapse @ b @ scale / n), aa=float(scale @ b @ scale / n))
# Part 2: GC129 NI family, flavour by flavour
def rec(k, lab, A): return json.loads((R129 / f"{k}_{lab}_A{A:.12f}_Lt12.json").read_text())
def cost(lab, A):
    c = rec('cfg', lab, A); w = np.array(c['weights']); Lz = c['Lz']; prof = [A * np.cos(2 * np.pi * (j + 0.5) / Lz) for j in range(Lz)]
    keyf = (lambda f: round(abs(f), 12)) if lab == 'tt' else (lambda f: round(f, 12))
    u = sum(np.array(rec('uni', lab, keyf(f))['W']) for f in prof) / Lz
    return float(np.sum(w * (np.array(c['W']) - u))) / (Lz * 12 ** 3)
t05, n05, n6 = cost('tt', 0.05), cost('NI', 0.05), cost('NI', 0.6)
out['GC129_NI'] = dict(kappa_NI=n05 / t05, growth=n6 / (144 * n05))
Path('results/EX-GC179/EX-GC179_recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))
