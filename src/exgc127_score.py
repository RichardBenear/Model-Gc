"""EX-GC127 Stage 1 scorer (frozen predictions in spec/EX-GC127_plan.md; G1 tolerance amended before production, see
explore/LOG.md) -> results/EX-GC127/EX-GC127_results.json. CVM, our construction.
Conventions: h = (tt, nn, pp) amplitudes on the unit tensors of exgc127.E; quadratic form Q(h) = h^T K h with K built from
responses Pi(e) = e.Pi.e (diagonals) and Pi(ei+ej) - Pi(ei) - Pi(ej) = 2 K_ij. Number = volume: tr h = tt + nn + sqrt2 pp = 0.
Stationarity of Q(h) + J tt with nn eliminated; outputs A = h_tt, B = h_nn, C = h_yy = pp/sqrt2.
"""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC127'; k6 = lambda v: round(v, 6)
BASE = (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7); S = 0.5; MU = 0.05; L = 28; Q = 0.005; QH = 4 * np.sin(Q / 2) ** 2
PHYS = (0.1, 0.2, 0.3); PV = (0.4, 0.5, 0.6)
KEYS = ('tt', 'nn', 'pp'); EV = dict(tt=np.array([0, 0, 0, 1.0]), nn=np.array([1.0, 0, 0, 0]), pp=np.array([0, 1, 1, 0]) / np.sqrt(2))


def weights():
    A = np.array([[m ** k for m in PV] for k in (0, 2, 4)]); b = -np.array([sum(f ** k for f in PHYS) for k in (0, 2, 4)])
    return [(m * S, 1.0) for m in PHYS] + [(m * S, w) for m, w in zip(PV, np.linalg.solve(A, b))]


def rec(path):
    return json.loads(path.read_text())['resp']['Pi']


def st(m, lab): return rec(OUT / 'records' / f"st_m{m:.6f}_L{L}_Q{Q:.6f}_{lab}.json")


def g124(kind, m, Qv, lab): return rec(ROOT / 'results/EX-GC124/records' / f"{kind}_m{m:.6f}_L{L}_Q{Qv:.6f}_{lab}.json")


def kmat(m):
    d = {k: st(m, k) for k in KEYS}; K = np.diag([d[k] for k in KEYS])
    for i, j in ((0, 1), (0, 2), (1, 2)):
        K[i, j] = K[j, i] = (st(m, f'{KEYS[i]}+{KEYS[j]}') - d[KEYS[i]] - d[KEYS[j]]) / 2
    return K


def umat(m):
    xx, xxyy, xy = (g124('uni', m, 0.0, k) for k in ('xx', 'xxyy', 'xy')); a = xx; b = (xxyy - 2 * xx) / 2
    U = np.zeros((3, 3))
    for i, ki in enumerate(KEYS):
        for j, kj in enumerate(KEYS):
            ei, ej = EV[ki], EV[kj]; U[i, j] = a * (ei * ej).sum() + b * (np.outer(ei, ej).sum() - (ei * ej).sum())
    return U


def solve(K):
    P = np.array([[1.0, 0], [-1.0, -np.sqrt(2)], [0, 1.0]])            # (A, pp) -> (tt, nn, pp) with tr h = 0
    M = P.T @ K @ P; x = np.linalg.solve(2 * M, -np.array([1.0, 0]))
    h = P @ x; A, B, C = h[0], h[1], h[2] / np.sqrt(2); return dict(A=A, B=B, C=C, gamma=-C / A, nn_over_tt=B / A)


def fp(F0):
    """Continuum Fierz-Pauli static kernel (Euclidean), normalised so a unit TT tensor has stiffness F0 per q^2:
    Q = (2 F0) [1/2 sum h^2 - B^2 + B trh - 1/2 trh^2] in components (A, B, C, C); expressed on the unit basis."""
    def L(h):
        A, B, C = h[0], h[1], h[2] / np.sqrt(2); hh = np.array([B, C, C, A]); tr = hh.sum()
        return 2 * F0 * (0.5 * (hh ** 2).sum() - B ** 2 + B * tr - 0.5 * tr ** 2)
    K = np.zeros((3, 3)); I = np.eye(3)
    for i in range(3):
        K[i, i] = L(I[i])
        for j in range(i + 1, 3): K[i, j] = K[j, i] = (L(I[i] + I[j]) - L(I[i]) - L(I[j])) / 2
    return K


if __name__ == '__main__':
    W = weights(); res = {}
    # gates
    g1 = [dict(m=m, diff=st(m, 'tt') - g124('tim', m, Q, 'xx')) for m, _ in W]
    F0 = sum(w * (g124('tim', m, Q, 'xy') - g124('uni', m, 0.0, 'xy')) / 2 / QH for m, w in W)
    Kbal = sum(w * (kmat(m) - umat(m)) / QH for m, w in W)                 # LNO kernel (per q-hat^2)
    Ktt_alt = sum(w * (g124('tim', m, Q, 'xx') - umat(m)[0, 0]) / QH for m, w in W)
    G1 = dict(per_flavour=g1, max_abs=max(abs(x['diff']) for x in g1), Ktt_new=Kbal[0, 0], Ktt_from_GC124=Ktt_alt,
              rel_to_F0=abs(Kbal[0, 0] - Ktt_alt) / F0)
    G1['pass'] = bool(G1['max_abs'] <= 1e-12 and G1['rel_to_F0'] <= 1e-3)
    Kfp = fp(F0); c = solve(Kfp)
    G2 = dict(gamma=c['gamma'], nn_over_tt=c['nn_over_tt']); G2['pass'] = bool(abs(c['gamma'] - 1) <= 1e-10 and abs(c['nn_over_tt'] - 1) <= 1e-10)
    res['F0'] = F0; res['K_LNO'] = Kbal.tolist(); res['K_FP'] = Kfp.tolist(); res['G1'] = G1; res['G2'] = G2
    s = solve(Kbal); res['LNO'] = s
    res['P1'] = dict(phi=s['A'] / 2, control_phi=c['A'] / 2, passed=bool(s['A'] < 0 and c['A'] < 0))   # J = +1 is a positive mass (GR control: clock slows, A < 0)
    res['P2'] = dict(gamma=s['gamma'], passed=bool(abs(s['gamma'] - 1) <= 0.02))
    res['P3'] = dict(G_clock_over_G_tensor=s['A'] / c['A'], passed=bool(abs(s['A'] / c['A'] - 1) <= 0.02))
    res['P4'] = dict(nn_over_tt=s['nn_over_tt'], passed=bool(abs(s['nn_over_tt'] - 1) <= 0.03))
    # raw kernel: nothing removed (per Q, not per q-hat^2)
    Kraw = sum(w * kmat(m) for m, w in W); Ubal = sum(w * umat(m) for m, w in W)
    v = np.array([-3.0, 1.0, np.sqrt(2)]); v /= np.linalg.norm(v)             # clock-vs-space: tt -3, nn 1, yy 1, zz 1 (traceless)
    uni_cs = v @ Ubal @ v; q2_cs = QH * (v @ Kbal @ v); r = solve(Kraw)
    res['raw'] = dict(K=Kraw.tolist(), solution=r, uniform_clock_vs_space=uni_cs, q2_part_clock_vs_space=q2_cs,
                      ratio=abs(uni_cs / q2_cs), A_raw_over_A_LNO_scaled=r['A'] * QH / s['A'])
    res['P5'] = dict(ratio=abs(uni_cs / q2_cs), A_raw_over_A_LNO=r['A'] * QH / s['A'],
                     passed=bool(abs(uni_cs / q2_cs) >= 50 and (abs(r['A'] * QH / s['A']) < 0.1 or r['A'] * s['A'] < 0)))
    res['all_gates'] = G1['pass'] and G2['pass']
    (OUT / 'EX-GC127_results.json').write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps({k: v for k, v in res.items() if k not in ('K_LNO', 'K_FP', 'raw')}, indent=1, default=float))
    print('raw', json.dumps({k: v for k, v in res['raw'].items() if k != 'K'}, indent=1, default=float))
