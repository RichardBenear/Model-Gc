"""EX-GC231 Stage B (EXPLORATORY; CVM is our construction): wrong-direction leakage of the Wilson fermion on flat 4D Poisson networks vs r.
G+-(z) = sum over pairs (i, j) with z_j - z_i in a bin of V_j tr[(1 +- gamma_z)/2 S_ji], S = (D + m)^-1 = K^-1 diag(V); W(r) = sum_z |G-| / sum_z |G+|, z in [1.5, 5].
python src/exgc231.py"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import json, time, platform
import numpy as np
from exgc203 import B, F, Path, Ripple
OUT = Path(__file__).resolve().parents[1] / 'results/EX-GC231'; BOX = np.array([4., 4., 16., 4.]); MASS = 0.6; RS = [0.5, 0.75, 0.9, 1.0, 1.1, 1.25, 1.5]
EDGES = np.arange(0, 8.01, 0.5); WIN = (1.5, 5.0); SPIN = (-1, -1, -1, -1)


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


def control(spin):
    """near-hypercubic grid (jitter 0.02) with the stars forced to the hypercubic values (1 on axis links, 0 on the rest) and V = 1"""
    g_ = np.stack(np.meshgrid(*[np.arange(int(b)) for b in BOX], indexing='ij'), -1).reshape(-1, 4) + 0.5; Y = g_ + 0.02 * (np.random.default_rng(5).random(g_.shape) - 0.5)
    flat = Ripple('tt1', 0., 1, BOX[2]); cb = F.Combi(Y, flat, BOX, spin=spin); g = F.Geo(cb, Y, flat, risky=np.zeros(cb.N, bool)); g.star = np.where(g.star > 0.1, 1.0, 0.0); g.V = np.ones(g.N)
    return {str(r): corr(g, Y, r) for r in RS}


def exact_1d(L=16):
    """exact finite-box (antiperiodic Lz) hypercubic W at zero transverse momentum, t = 2, 3, 4 (the window's integer separations)"""
    p = (2 * np.arange(L) + 1) * np.pi / L; out = {}
    for r in [0.0, 0.1, 0.25] + RS:
        s_ = np.sin(p); M = MASS + r * (1 - np.cos(p)); D = s_ * s_ + M * M
        Gp = np.array([2 * np.mean((M * np.cos(p * t) + s_ * np.sin(p * t)) / D) for t in range(L)]); Gm = np.array([2 * np.mean((M * np.cos(p * t) - s_ * np.sin(p * t)) / D) for t in range(L)])
        out[str(r)] = float(np.abs(Gm[2:5]).sum() / np.abs(Gp[2:5]).sum())
    return out


def amended():
    """Amendment 1 (after the frozen run): transverse directions periodic, so the transverse sum is a true zero-momentum projection; control first."""
    global SPIN; SPIN = (1, 1, -1, 1); out = dict(spin=SPIN, rs=RS, edges=EDGES.tolist(), window=WIN); t0 = time.process_time()
    out['control_antiperiodic'] = control((-1, -1, -1, -1)); out['control_periodic'] = control(SPIN)
    for k in ('control_antiperiodic', 'control_periodic'): print(k, {r: round(v['W'], 6) for r, v in out[k].items()}, flush=True)
    out['nets'] = {}
    for s in (0, 1):
        rng = np.random.default_rng(seed_of(s)); Y = rng.random((rng.poisson(BOX.prod()), 4)) * BOX; flat = Ripple('tt1', 0., 1, BOX[2]); cb = F.Combi(Y, flat, BOX, spin=SPIN)
        g = F.Geo(cb, Y, flat, risky=np.zeros(cb.N, bool)); out['nets'][s] = {str(r): corr(g, Y, r) for r in RS}; print(s, {r: round(v['W'], 4) for r, v in out['nets'][s].items()}, flush=True)
    out['small_r_net0'] = {}
    rng = np.random.default_rng(seed_of(0)); Y = rng.random((rng.poisson(BOX.prod()), 4)) * BOX; flat = Ripple('tt1', 0., 1, BOX[2]); cb = F.Combi(Y, flat, BOX, spin=SPIN); g = F.Geo(cb, Y, flat, risky=np.zeros(cb.N, bool))
    for r in (0.0, 0.1, 0.25): out['small_r_net0'][str(r)] = corr(g, Y, r)
    out['exact_1d_periodic_box'] = exact_1d()
    out['cpu_s'] = time.process_time() - t0; (OUT / 'stageB_amended.json').write_text(json.dumps(out, indent=1) + '\n')


def main():
    OUT.mkdir(parents=True, exist_ok=True); out = dict(box=BOX.tolist(), mass=MASS, rs=RS, edges=EDGES.tolist(), window=WIN, nets={}); t0 = time.process_time()
    for s in (0, 1):
        rng = np.random.default_rng(seed_of(s)); Y = rng.random((rng.poisson(BOX.prod()), 4)) * BOX; flat = Ripple('tt1', 0., 1, BOX[2]); cb = F.Combi(Y, flat, BOX, spin=SPIN)
        g = F.Geo(cb, Y, flat, risky=np.zeros(cb.N, bool)); out['nets'][s] = dict(N=cb.N, incomplete=int(cb.incomplete), r={})
        for r in RS: out['nets'][s]['r'][str(r)] = c = corr(g, Y, r); print(s, r, 'W %.4f  Wrev %.4f' % (c['W'], c['W_rev']), flush=True)
    out['cpu_s'] = time.process_time() - t0; out['meta'] = dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__)
    (OUT / 'stageB.json').write_text(json.dumps(out, indent=1) + '\n')


if __name__ == '__main__':
    import sys
    amended() if sys.argv[1:] == ['amended'] else main()
