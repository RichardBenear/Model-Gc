"""EX-GC231 Stage B (EXPLORATORY; CVM is our construction): wrong-direction leakage of the Wilson fermion on flat 4D Poisson networks vs r.
G+-(z) = sum over pairs (i, j) with z_j - z_i in a bin of V_j tr[(1 +- gamma_z)/2 S_ji], S = (D + m)^-1 = K^-1 diag(V); W(r) = sum_z |G-| / sum_z |G+|, z in [1.5, 5].
python src/exgc231.py"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import json, time, platform
import numpy as np
from exgc203 import B, F, Path, Ripple
OUT = Path(__file__).resolve().parents[1] / 'results/EX-GC231'; BOX = np.array([4., 4., 16., 4.]); MASS = 0.6; RS = [0.5, 0.75, 0.9, 1.0, 1.1, 1.25, 1.5]
EDGES = np.arange(0, 8.01, 0.5); WIN = (1.5, 5.0)


def seed_of(s): return int(np.random.SeedSequence([20261228, 231, s]).generate_state(1)[0])


def corr(g, Y, r):
    K = g.operator(MASS, r).toarray(); S = np.linalg.inv(K) * np.repeat(g.V, 4)[None, :]; N = g.N
    S = S.reshape(N, 4, N, 4).transpose(0, 2, 1, 3)                            # S[i, j] = 4x4 block
    gz = B.gam(4)[2]; Pp = (np.eye(4) + gz) / 2; Pm = (np.eye(4) - gz) / 2
    tp = np.real(np.einsum('ab,ijba->ij', Pp, S)); tm = np.real(np.einsum('ab,ijba->ij', Pm, S))   # tr[P S_ij], S_ij propagates j -> i
    dz = (Y[:, 2][:, None] - Y[:, 2][None, :]) % BOX[2]                        # z_i - z_j in [0, Lz)
    w = g.V[:, None] * np.ones((1, N)); b = np.digitize(dz, EDGES) - 1; nb = len(EDGES) - 1; ok = (b >= 0) & (b < nb)
    Gp = np.bincount(b[ok], (tp * w)[ok], nb) / N; Gm = np.bincount(b[ok], (tm * w)[ok], nb) / N
    zc = 0.5 * (EDGES[1:] + EDGES[:-1]); sel = (zc >= WIN[0]) & (zc <= WIN[1])
    return dict(Gp=Gp.tolist(), Gm=Gm.tolist(), W=float(np.abs(Gm[sel]).sum() / np.abs(Gp[sel]).sum()), W_rev=float(np.abs(Gp[sel]).sum() / np.abs(Gm[sel]).sum()))


def main():
    OUT.mkdir(parents=True, exist_ok=True); out = dict(box=BOX.tolist(), mass=MASS, rs=RS, edges=EDGES.tolist(), window=WIN, nets={}); t0 = time.process_time()
    for s in (0, 1):
        rng = np.random.default_rng(seed_of(s)); Y = rng.random((rng.poisson(BOX.prod()), 4)) * BOX; flat = Ripple('tt1', 0., 1, BOX[2]); cb = F.Combi(Y, flat, BOX)
        g = F.Geo(cb, Y, flat, risky=np.zeros(cb.N, bool)); out['nets'][s] = dict(N=cb.N, incomplete=int(cb.incomplete), r={})
        for r in RS: out['nets'][s]['r'][str(r)] = c = corr(g, Y, r); print(s, r, 'W %.4f  Wrev %.4f' % (c['W'], c['W_rev']), flush=True)
    out['cpu_s'] = time.process_time() - t0; out['meta'] = dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__)
    (OUT / 'stageB.json').write_text(json.dumps(out, indent=1) + '\n')


if __name__ == '__main__':
    main()
