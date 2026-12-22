"""EX-GC171 post hoc diagnostic (decided after the Stage A results; NOT scored). Our construction.
The frozen reading (ii) turned the gammas as S_j g S_j^-1 while the ring links pull psi_{j+1} back with U, which is
the opposite sense to the transport (the turning is counted twice). Reading (ii') turns them consistently with the
transport, g -> S_j^-1 g S_j. Gauge argument: (ii') = lattice gammas with a single central holonomy link (w = 2: -1),
i.e. EX-GC164's theta = pi ring with a Wilson-Dirac fermion. Checks A3 (dispersion vs closed form) and A4 (windings).
-> results/EX-GC171/exgc171_posthoc.json"""
import json, sys, time
from pathlib import Path
import numpy as np
from scipy.linalg import expm
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc171 as X

def site_gammas_consistent(w, n, reading=None):
    out = []
    for j in range(n):
        S = expm(-(w * np.pi * j / (2 * n)) * X.G12); Si = np.linalg.inv(S)
        out.append([Si @ g @ S for g in X.G])
    return out

orig = X.site_gammas
X.site_gammas = lambda w, n, reading: site_gammas_consistent(w, n) if reading == 'iic' else orig(w, n, reading)
t0 = time.process_time()
out = dict(A3=[], A4=[])
dirs = {'in_plane': [1, 0, 0, 0], 'out_plane': [0, 0, 1, 0], 'diag12': [2 ** -.5, 2 ** -.5, 0, 0], 'time': [0, 0, 0, 1]}
for n in (4, 8, 12, 16, 24):
    s0 = X.smin(X.Dmat(np.zeros(4), 2, n, 'iic', 1)[0]); dev = 0.0; c2 = {}
    for name, d in dirs.items():
        sig = {}
        for s in (0.01, 0.02, 0.04, 0.08):
            p = s * np.array(d); sig[s] = X.smin(X.Dmat(p, 2, n, 'iic', 1)[0])
            dev = max(dev, abs(sig[s] - X.sigma_closed(p, n, 1)))
        a, b = (sig[0.01] ** 2 - s0 ** 2) / 1e-4, (sig[0.02] ** 2 - s0 ** 2) / 4e-4
        c2[name] = (4 * a - b) / 3
    out['A3'].append(dict(n=n, sigma0=s0, closed_dev=dev, c2=c2, aniso=abs(c2['in_plane'] - c2['out_plane']) / c2['out_plane']))
    print('A3', n, dev, {k: round(v, 6) for k, v in c2.items()}, flush=True)
for n in (4, 8, 12):
    for r in (1, -1):
        v = {w: X.V(w, n, 'iic', r, 12) for w in range(4)}
        out['A4'].append(dict(n=n, r=r, V=v))
        print('A4', n, r, {w: x - v[0] for w, x in v.items()}, flush=True)
# random-p check of the gauge argument at w = 2: full singular spectra equal to the GC164-type ring (lattice gammas,
# links identity except one link = -1)
rng = np.random.default_rng(7); worst = 0.0
for n in (4, 12):
    R = np.zeros((4 * n, 4 * n), complex)
    for j in range(n):
        a = slice(4 * j, 4 * j + 4); b = slice(4 * ((j + 1) % n), 4 * ((j + 1) % n) + 4); c = slice(4 * ((j - 1) % n), 4 * ((j - 1) % n) + 4)
        ph_f = -1.0 if j == n - 1 else 1.0; ph_b = -1.0 if j == 0 else 1.0
        R[a, a] += X.T * np.eye(4); R[a, b] += -X.T * ph_f * X.PR; R[a, c] += -X.T * ph_b * X.PL
    for p in rng.uniform(-np.pi, np.pi, size=(10, 4)):
        A = X.Dmat(p, 2, n, 'iic', 1)[0]
        B = X.D4_blocks(p[None], orig(0, n, 'i'), 1)[0] + R
        worst = max(worst, float(np.abs(np.linalg.svd(A, compute_uv=False) - np.linalg.svd(B, compute_uv=False)).max()))
out['gauge_check_max_sv_diff'] = worst
out['cpu_s'] = time.process_time() - t0
print('gauge check', worst, 'cpu', out['cpu_s'])
(X.D / 'exgc171_posthoc.json').write_text(json.dumps(out, indent=1, default=float))
