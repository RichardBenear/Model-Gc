"""EX-GC185 (desk): which metric helicities does the Kleinert-Zaanen world-nematic energy
E = (1/2 eps_c) G_ij (1/-d^2) G_ij  (arXiv cond-mat/0309379, Eq. 20) share with Einstein-Hilbert?
G_ij = linearised 3D Einstein tensor (double curl) of h_ij; EH = static Fierz-Pauli quadratic form (TT normalised to
k^2 |h|^2, as in EX-GC182). Also finds the trace coefficient b in a G.G + b (tr G)^2 (both with 1/-d^2) that would
reproduce EH. CVM project, our construction.   python src/exgc185_helicity.py -> results/EX-GC185/EX-GC185_helicity.json"""
import json
import numpy as np
eps = np.zeros((3, 3, 3))
for i, j, k in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]: eps[i, j, k], eps[i, k, j] = 1, -1
rng = np.random.default_rng(20261224); kv = rng.normal(size=3); k2 = kv @ kv; kh = kv / np.sqrt(k2); P = np.eye(3) - np.outer(kh, kh)
G = lambda h: -0.5 * np.einsum('ikl,jmn,k,m,ln->ij', eps, eps, kv, kv, h)
def EH(h):
    tr = np.trace(h); d = h @ kv; return k2 * np.sum(h * h) - k2 * tr * tr + 2 * tr * (kv @ d) - 2 * d @ d
a = rng.normal(size=3); a -= kh * (kh @ a); a /= np.linalg.norm(a); b = np.cross(kh, a)
modes = {'TT_cross': np.outer(a, b) + np.outer(b, a), 'TT_plus': np.outer(a, a) - np.outer(b, b), 'scalar_transverse_trace': P.copy(),
         'longitudinal_kk': np.outer(kh, kh), 'vector_gauge': np.outer(kh, a) + np.outer(a, kh)}
out = {}
for n, h in modes.items():
    g = G(h); nrm = k2 * np.sum(h * h)
    out[n] = dict(EH=EH(h) / nrm, hG=float(np.sum(h * g)) / nrm, KZ_GG=float(np.sum(g * g)) / k2 / nrm, trG2=float(np.trace(g) ** 2) / k2 / nrm)
# a GG + b trG^2 proportional to EH on TT and scalar: 0.25 a + 0.5 b = -0.25 a  ->  b = -a
s = out['scalar_transverse_trace']; t = out['TT_cross']
out['b_over_a_for_EH'] = float((-t['KZ_GG'] - s['KZ_GG']) / s['trG2'])
json.dump(out, open('results/EX-GC185/EX-GC185_helicity.json', 'w'), indent=1); print(json.dumps(out, indent=1))
