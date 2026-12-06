"""EX-GC120 separate recompute. (a) Engine spot check: Hamiltonian built with Kronecker products, ground-state projector
from sign(H) = H (H^2)^-1/2, entropy from the restricted projector; compared with exgc120.job at N 8 for two masses.
(b) Analysis from raw records: PV weights re-solved by least squares (GC119 rows), mean over parities, ratios.
-> results/EX-GC120/EX-GC120_recompute.json. CVM, our construction."""
import json, math, sys
from pathlib import Path
import numpy as np
from scipy.linalg import sqrtm
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC120'


def H2(m, ky, kz, L):
    X = np.diag(np.ones(L - 1), 1); s = np.diag([(-1) ** x for x in range(L)]); I2 = np.eye(2)
    Py = np.array([[0, 1], [np.exp(2j * ky), 0]]); Pz = np.array([[0, 1], [np.exp(2j * kz), 0]]); sy = np.diag([1, -1])
    hx = np.kron(X, np.eye(4)) * 0.5j; hy = np.kron(s, np.kron(Py, I2)) * 0.5j; hz = np.kron(s, np.kron(sy, Pz)) * 0.5j
    H = hx + hy + hz; H = H + H.conj().T
    return H + m * np.kron(s, np.kron(sy, sy))


def SA(m, N, L, a=0.9):
    u = (np.arange(N) + 0.5) / N * 2 * np.pi - np.pi; ks = (u - a * np.sin(u)) / 2; w = 1 - a * np.cos(u); tot = 0.0
    for i in range(N):
        for j in range(N):
            H = H2(m, ks[i], ks[j], L); P = 0.5 * (np.eye(4 * L) - H @ np.linalg.inv(sqrtm(H @ H)))
            nu = np.linalg.eigvalsh(P[4 * (L // 2):, 4 * (L // 2):]).clip(1e-15, 1 - 1e-15)
            tot += w[i] * w[j] * float(-(nu * np.log(nu) + (1 - nu) * np.log(1 - nu)).sum())
    return tot / N ** 2 / 4


sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc120 as E
out = dict(engine={})
for m in (0.1, 0.5):
    E.REC = Path('/nonexistent'); u = (np.arange(8) + 0.5) / 8 * 2 * np.pi - np.pi
    a = SA(m, 8, 40)
    # driver's job writes records; reproduce its sum inline without writing
    ks = (u - 0.9 * np.sin(u)) / 2; w = 1 - 0.9 * np.cos(u); t = 0.0
    for i in range(8):
        for j in range(i, 8):
            Ev, V = np.linalg.eigh(E.Hk(m, ks[i], ks[j], 40)); occ = V[:, Ev < 0]; C = occ @ occ.conj().T
            t += (1 if i == j else 2) * w[i] * w[j] * E.ent(C[80:, 80:])
    out['engine'][str(m)] = dict(recompute=a, driver=t / 64 / 4, rel=a / (t / 256) - 1)
rec = [json.loads(p.read_text()) for p in (OUT / 'records').glob('*.json')]
phys = [0.1, 0.2, 0.3]; rows = dict(c0=lambda m: 1.0, c2=lambda m: m ** 2, c4=lambda m: m ** 4, c6=lambda m: m ** 6, c4l=lambda m: m ** 4 * math.log(m ** 2))
des = dict(M6=([0.4, 0.5, 0.6, 0.7], ['c0', 'c2', 'c4', 'c6']), M4ln=([0.4, 0.5, 0.6, 0.7], ['c0', 'c2', 'c4', 'c4l']), both=([0.4, 0.5, 0.6, 0.7, 0.8], ['c0', 'c2', 'c4', 'c6', 'c4l']))
F0 = {k: v['F0'] for k, v in json.loads((ROOT / 'results/EX-GC119/EX-GC119_recompute.json').read_text()).items()}


def val(m, N):
    r = [x for x in rec if abs(x['m'] - m) < 1e-9 and x['N'] == N and x['L'] != 200]; assert len(r) == 1
    return (r[0]['SA_even'] + r[0]['SA_odd']) / 2


for d, (M, C) in des.items():
    A = np.array([[rows[c](m) for m in M] for c in C]); b = -np.array([sum(rows[c](f) for f in phys) for c in C])
    fl = [(m, 1.0) for m in phys] + list(zip(M, np.linalg.lstsq(A, b, rcond=None)[0]))
    s1 = sum(w * val(m, 28) for m, w in fl); s05 = sum(w * val(m / 2, 28) for m, w in fl)
    out[d] = dict(S_mu01=s1, ratio_to_4piF0=s1 / (4 * math.pi * F0[d]), mu_ratio=s05 / s1)
(OUT / 'EX-GC120_recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))
