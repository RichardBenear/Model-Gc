"""EX-GC197 separate recompute.  (a) dense path: own correlator loop over ordered pairs with t > 0 and a sparse solve, on a few networks, against
src/exgc197.py.  (b) continuum check of the target c = 1 - J without the bubble formula: exact determinants of
-d_x^2 + k_y^2 + m^2 e^{2 phi(x)} in a Fourier basis, with three heavy regulators (sums of m^0, m^2, m^4 cancel, so the mode cutoff converges), against flat space of equal area.
python src/exgc197_recompute.py corr | cont"""
import sys, json, os
os.environ['OMP_NUM_THREADS'] = '1'
from pathlib import Path
import numpy as np
from scipy.special import iv
OUT = Path('results/EX-GC197')
def corr():
    import exgc196 as e, exgc197 as g; res = []
    for s in range(3):
        P, B = e.points(np.random.default_rng([197, 1, s]).random((900, 2)), 0, 1); i, j, w, A, T, *_ = e.intrinsic(P, B, 0, 1); K = np.zeros((900, 900)); K[i, j] = K[j, i] = -w; K -= np.diag(K.sum(1)); v = np.zeros(900); [np.add.at(v, T[:, c], A / 3) for c in range(3)]
        C, Pi = g.flat(s); m, q = .4, 1; lam, U = np.linalg.eigh(K + m * m * np.diag(v)); G = (U / lam) @ U.T; tot = {2: 0., 9: 0.}; pi = 0.
        for a in range(900):
            for ax in (0, 1):
                dt = (P[:, ax] - P[a, ax] + B / 2) % B - B / 2; dx = P[:, 1 - ax] - P[a, 1 - ax]; pi += v[a] * (v * G[a] ** 2 * np.cos(2 * np.pi * dt / B)).sum() / (2 * B * B)
                for b in tot: h = (dt > 0) & (np.floor(dt / .5 + .5) == b); tot[b] += (G[a, h] * np.cos(2 * np.pi * dx[h] / B)).sum() / (2 * B * B)
        res.append(dict(rel=[float(tot[b] / C[q, 1, b] - 1) for b in tot], rel_Pi=float(pi / Pi[q, 1] - 1))); print(res[-1])
    return res
def cont(cut=60, eps=.5):
    """units: k = 1 for the ripple; box L = 2 pi n; eps as in the run"""
    n = 2; L = 2 * np.pi * n; Lf = L * np.sqrt(iv(0, 2 * eps)); out = []
    from scipy.linalg import cholesky_banded
    def lnd(M2, L, eps, KX, ky):
        q = 2 * np.pi * np.arange(-KX, KX + 1) / L; b = 14 if eps else 0; ab = np.zeros((b * n + 1, len(q)))
        for h in range(b + 1): ab[h * n if b else 0, :] = M2 * iv(h, 2 * eps) if eps else M2                     # e^{2 eps cos x}: harmonics couple modes n apart
        ab[0] += q ** 2 + ky ** 2; return 2 * np.log(cholesky_banded(ab, lower=True)[0]).sum()
    for r in (.5, 1., 2., 4.):
        row = []
        for Mh in (6., 12.):
            Ms = np.array([Mh, 1.5 * Mh, 2 * Mh]) ** 2; a = np.linalg.solve(np.array([Ms ** 0, Ms, Ms ** 2]), [-1, -r * r, -r ** 4]); val = 0.
            for ep, box in ((eps, L), (0., Lf)):
                KX = int(cut * Mh * box / 2 / np.pi) ; s = 0.
                for iy in range(0, KX + 1): ky = 2 * np.pi * iy / box; f = lnd(r * r, box, ep, KX, ky) + sum(a[c] * lnd(Ms[c], box, ep, KX, ky) for c in range(3)); s += f * (1 if iy == 0 else 2)
                val += .5 * s * (1 if ep else -1)
            row.append(val / (-np.pi * n * n * eps * eps / 12))
        s = np.sqrt(1 + 4 * r * r); J = 24 * np.pi * (r * r / 4 / np.pi - r ** 4 / (2 * np.pi * s) * np.log((s + 1) / (s - 1))); out.append(dict(m_over_k=r, c_regulator_6_12=row, extrapolated=row[1] + (row[1] - row[0]) / 3, one_minus_J=1 - J)); print(out[-1], flush=True)
    return out
if __name__ == '__main__': (OUT / f'EX-GC197_recompute_{sys.argv[1]}.json').write_text(json.dumps(globals()[sys.argv[1]](), indent=1))
