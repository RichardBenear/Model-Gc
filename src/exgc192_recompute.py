"""EX-GC192 separate recompute (imports nothing from src/exgc192.py).
(a) T2 by algebra: a palindromic product of exponentials of anticommuting Gammas stays U = c - i v.Gamma (c^2+|v|^2 = 1), so
    omega = atan2(|v|, c), n = v/|v| and per k  I = (1/2)|dn|^2 cot(omega).  T1 is n = (s/a, m)/E, omega = E tau.
(b) F5: evolve single modes tick by tick through a slow out-and-back size change; extra phase vs sum d^2 I / 2.
(c) post hoc robustness: larger grid, sin k hops, hop order.
python src/exgc192_recompute.py -> results/EX-GC192/EX-GC192_recompute.json"""
import json, time, itertools
from pathlib import Path
import numpy as np
from scipy.linalg import expm
OUT = Path('results/EX-GC192'); R = json.loads((OUT / 'EX-GC192_results.json').read_text())
def modes(L, kind='half'):
    k = 2 * np.pi * (np.arange(L) + .5) / L; f = 2 * np.sin(k / 2) if kind == 'half' else np.sin(k)
    return np.array(np.meshgrid(f, f, f)).reshape(3, -1)
def sandwich(c, v, j, th):
    """e^{-i th G_j}(c - i v.G)e^{-i th G_j}: only (c, v_j) rotate by 2 th"""
    C, S = np.cos(2 * th), np.sin(2 * th); w = v.copy(); w[j] = v[j] * C + c * S; return c * C - v[j] * S, w
def cv(s, m, tau, r, e, order=(0, 1, 2), split=True):
    q = tau * s * np.exp(-e * np.asarray(r, float))[:, None]
    if not split: E = np.sqrt((q ** 2).sum(0) + (m * tau) ** 2); return np.cos(E), np.vstack([q, np.full(q.shape[1], m * tau)]) * np.sin(E) / E
    a, b, z = order; v = np.zeros((4, s.shape[1])); v[z] = np.sin(q[z]); c = np.cos(q[z])
    for j, th in ((b, q[b] / 2), (a, q[a] / 2), (3, np.full(s.shape[1], m * tau / 2))): c, v = sandwich(c, v, j, th)
    return c, v
def I(s, m, tau, r, h=1e-5, mean=True, **kw):
    n = lambda e: (lambda c, v: (v / np.linalg.norm(v, axis=0), np.arctan2(np.linalg.norm(v, axis=0), c)))(*cv(s, m, tau, r, e, **kw))
    dn = (n(h)[0] - n(-h)[0]) / (2 * h); val = .5 * (dn ** 2).sum(0) / np.tan(n(0.)[1]); return float(val.mean()) if mean else val
SC, SH = (1, 1, 1), (1, -1, 0); t0 = time.time(); res = {}
# (a) compare whole tables
dev1, dev2 = [], []
for m, d in R['T1'].items():
    M = float(m)
    for x, a, b in zip(d['x'], d['scale'], d['shear']):
        tau = x * np.pi / np.sqrt(12 + M * M); s = modes(48); dev1 += [abs(I(s, M, tau, SC, split=False) - a), abs(I(s, M, tau, SH, split=False) - b)]
for m, d in R['T2'].items():
    M = float(m)
    for x, a, b, *_ in d['rows']:
        tau = x * np.pi / np.sqrt(12 + M * M); s = modes(16); dev2 += [abs(I(s, M, tau, SC) - a), abs(I(s, M, tau, SH) - b)]
res['T1_max_abs_dev'], res['T2_max_abs_dev'] = max(dev1), max(dev2); print(res)
# (b) direct evolution
P = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1. + 0j, -1])]
G = [np.kron(P[0], p) for p in P] + [np.kron(P[2], np.eye(2))]
def U(s, m, tau, r, e, split):
    q = [tau * s[i] * np.exp(-e * r[i]) for i in range(3)]
    if not split: return expm(-1j * (sum(q[i] * G[i] for i in range(3)) + m * tau * G[3]))
    E = lambda j, t: expm(-1j * t * G[j]); A = E(3, m * tau / 2) @ E(0, q[0] / 2) @ E(1, q[1] / 2); B = E(1, q[1] / 2) @ E(0, q[0] / 2) @ E(3, m * tau / 2)
    return A @ E(2, q[2]) @ B
def direct(s, m, tau, r, split, N=400, dm=1e-3):
    s = np.array(s, float); prof = dm * np.sin(2 * np.pi * (np.arange(N) + .5) / N) * np.sin(np.pi * (np.arange(N) + .5) / N) ** 2; e = np.r_[0, np.cumsum(prof)]
    u0 = U(s, m, tau, r, 0., split); w, V = np.linalg.eig(u0); occ = V[:, np.angle(w) > 0]; occ = np.linalg.qr(occ)[0]; assert occ.shape[1] == 2
    psi = occ.copy(); dyn = 0.
    for x in e: 
        u = U(s, m, tau, r, x, split); psi = u @ psi; dyn += 2 * np.arccos(np.clip(np.trace(u).real / 4, -1, 1))
    ph = np.angle(np.linalg.det(occ.conj().T @ psi) * np.exp(-1j * dyn))
    pred = .5 * sum(d * d * I(s[:, None] * np.exp(-(x + d / 2) * np.array(r, float))[:, None], m, tau, r, split=split) for d, x in zip(prof, e))
    om = np.arccos(np.trace(u0).real / 4); return dict(s=s.tolist(), m=m, tau=tau, r=list(r), split=split, pair_over_pi=float(2 * om / np.pi), direct=float(ph), predicted=float(pred), ratio=float(ph / pred))
res['F5'] = [direct(*a) for a in (((.5, .3, .8), .5, .3, SC, False), ((1.5, 1.2, .8), 2., .75, SC, False), ((1.5, 1.2, .8), 2., .75, SH, False), ((1.9, 1.7, 1.8), .2, 1.09, SC, True), ((1.9, 1.7, 1.8), .2, 1.09, SH, True), ((.5, .3, .8), .5, .5, SH, True))]
for f in res['F5']: print({k: f[k] for k in ('split', 'r', 'pair_over_pi', 'direct', 'predicted', 'ratio')})
# (c) robustness of the T2 window
rob = []
for kind, L in (('half', 64), ('sin', 64)):
    s = modes(L, kind); smax = s.max()
    for m in (.05, .2, .5):
        for hop in np.arange(.40, .96, .05):                      # largest hop angle / pi
            tau = hop * np.pi / smax; v = [I(s, m, tau, r) for r in (SC, SH, (1, 0, -1), (0, 1, -1))]; un = [I(s, m, tau, r, split=False) for r in (SC, SH)]
            rob.append(dict(kind=kind, m=m, hop_over_pi=round(float(hop), 2), scale=v[0], shears=v[1:], GR=bool(v[0] < 0 < min(v[1:])), ratios=[v[0] / q for q in v[1:]], unsplit=un))
res['robust'] = rob
for q in rob: print(q['kind'], q['m'], q['hop_over_pi'], q['GR'], '%.4f' % q['scale'], np.round(q['shears'], 4), np.round(q['ratios'], 2), 'unsplit', np.round(q['unsplit'], 4))
res['wall_s'] = round(time.time() - t0, 1); (OUT / 'EX-GC192_recompute.json').write_text(json.dumps(res, indent=1)); print(res['wall_s'])
