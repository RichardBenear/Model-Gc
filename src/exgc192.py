"""EX-GC192 (exploratory, desk): does the fermion vacuum supply a phase on size changes that turns the same way as
matter's phase (GR's sign, EX-GC191)?  CVM, our construction.  Forecasts: explore/LOG.md row.
Per tick, a slow change r_i = d ln a_i gives the vacuum the phase exp(+ i I(r) / 2),
  I(r) = (1/V) sum_k sum_{pairs} |<e| r.d |o>|^2 cot(Delta tau / 2)      (continuous time: 2 |A|^2 / Delta per tau).
I > 0 is an ordinary (wrong) kinetic phase; GR: I(1,1,1) < 0 < I(1,-1,0), ratio -3.
T1: ticks sample exp(-i H tau), H = sum_i alpha_i s_i / a_i + m beta, s = 2 sin(k/2): closed form.
T2: symmetric split-step walk with the same angles: 4 x 4 matrices.
python src/exgc192.py -> results/EX-GC192/EX-GC192_results.json"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ[k] = '1'
import json, time, platform
from pathlib import Path
import numpy as np
SC, SH = np.array([1., 1, 1]), np.array([1., -1, 0])

def grid(L):
    k = 2 * np.pi * (np.arange(L) + 0.5) / L - np.pi; s = 2 * np.sin(k / 2)
    return np.stack(np.meshgrid(s, s, s, indexing='ij'), -1).reshape(-1, 3)

def T1(s, m, r, tau=None):
    """tau None: continuous-time inertia per unit time^2; else I per tick"""
    E2 = (s ** 2).sum(1) + m * m; u = s * r; perp = (u ** 2).sum(1) - ((u * s).sum(1)) ** 2 / E2
    E = np.sqrt(E2); w = perp / (2 * E2)                                    # sum over pairs |A|^2 (2 x 2 states)
    return float(np.mean(w / E)) if tau is None else float(np.mean(w / np.tan(E * tau)))

sx, sy, sz, I2 = np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1., -1]), np.eye(2)
AL = [np.kron(sx, q) for q in (sx, sy, sz)]; BE = np.kron(sz, I2)
def ex(G, th): return np.cos(th)[:, None, None] * np.eye(4) - 1j * np.sin(th)[:, None, None] * G
def walk(s, m, tau, r, eps):
    c = tau * s * np.exp(-eps * r); M = ex(BE, np.full(len(s), m * tau / 2)); X, Y = ex(AL[0], c[:, 0] / 2), ex(AL[1], c[:, 1] / 2)
    return M @ X @ Y @ ex(AL[2], c[:, 2]) @ Y @ X @ M
def T2(s, m, tau, r, h=1e-4):
    U = walk(s, m, tau, r, 0.); D = (walk(s, m, tau, r, h) - walk(s, m, tau, r, -h)) / (2 * h); Ud = U.conj().transpose(0, 2, 1)
    _, v = np.linalg.eigh((U + Ud) / 2 + 0.7312 * (U - Ud) / 2j); vd = v.conj().transpose(0, 2, 1)
    lam = np.einsum('kii->ki', vd @ U @ v); w = -np.angle(lam); X = np.abs(vd @ D @ v) ** 2
    occ = w < 0; bad = int((occ.sum(1) != 2).sum()); pair = (~occ)[:, :, None] & occ[:, None, :]
    dw = w[:, :, None] - w[:, None, :]; den = np.abs(lam[:, :, None] - lam[:, None, :]) ** 2
    val = np.where(pair, X / np.where(pair, den, 1) / np.tan(np.where(pair, dw, 1) / 2), 0)
    return float(val.sum((1, 2)).mean()), float(np.abs(w).max() / np.pi), bad

def flips(x, v):
    v = np.array(v); i = np.where(v < 0)[0]; return float(x[i[0]]) if len(i) else None

def main():
    t0 = time.time(); res = {}; s96, s48, s16 = grid(96), grid(48), grid(16)
    mus = 0.1 * np.arange(1, 7); C = np.array([1, 1, 1, -1, -1, -1.])         # design A weights solved below
    # weights: 3 flavours with +1 and 3 partners c4..c6 with STr m^0 = m^2 = m^4 = 0
    P = np.vstack([mus[3:] ** (2 * j) for j in range(3)]); C[3:] = np.linalg.solve(P, -np.array([(mus[:3] ** (2 * j)).sum() for j in range(3)]))
    pv = {n: float(sum(c * T1(s96, m, r) for c, m in zip(C, mus))) for n, r in (('scale', SC), ('shear', SH))}
    res['G1'] = dict(weights=C.tolist(), **pv, ratio=pv['scale'] / pv['shear']); res['G2'] = dict(twice_scale=2 * pv['scale'], R0=-0.004002)
    xs = np.round(np.r_[0.05, np.arange(0.1, 1.0, 0.05), 0.98], 3); res['T1'] = {}; res['F1'] = {}; g2 = []
    for m in (0.2, 0.5, 1., 2., 4.):
        Em = np.sqrt(12 + m * m); f = lambda r: [T1(s48, m, r, x * np.pi / Em) for x in xs]; a, b = f(SC), f(SH)
        res['T1'][str(m)] = dict(x=xs.tolist(), scale=a, shear=b, scale_flip=flips(xs, a), shear_flip=flips(xs, b), GR_pattern=bool(np.any((np.array(a) < 0) & (np.array(b) > 0))))
        res['F1'][str(m)] = dict(scale=T1(s48, m, SC), shear=T1(s48, m, SH)); t = 0.01 * np.pi / Em
        g2 += [T1(s48, m, r, t) * t / T1(s48, m, r) - 1 for r in (SC, SH)]
        print('T1', m, {k: res['T1'][str(m)][k] for k in ('scale_flip', 'shear_flip', 'GR_pattern')}, flush=True)
    res['G2']['max_rel_dev_x0.01'] = float(np.max(np.abs(g2))); print(res['G1'], res['G2'], res['F1'])
    res['T2'] = {}
    for m in (0.2, 0.5, 1., 2., 4.):
        rows = []
        for x in np.r_[0.05, np.arange(0.1, 1.55, 0.1)]:
            tau = x * np.pi / np.sqrt(12 + m * m); a = T2(s16, m, tau, SC); b = T2(s16, m, tau, SH); rows.append([float(x), a[0], b[0], a[1], a[2]])
        ok = [q for q in rows if q[3] < 0.98 and q[4] == 0]
        res['T2'][str(m)] = dict(columns='x, scale, shear, omega_max/pi, bad', rows=rows, usable=len(ok), scale_flip=flips([q[0] for q in ok], [q[1] for q in ok]),
                                 shear_flip=flips([q[0] for q in ok], [q[2] for q in ok]), GR_pattern=any(q[1] < 0 < q[2] for q in ok))
        print('T2', m, {k: v for k, v in res['T2'][str(m)].items() if k not in ('rows', 'columns')}, [round(q[3], 2) for q in rows], flush=True)
    m, x = 4., 0.9; tau = x * np.pi / np.sqrt(12 + m * m); h = [T1(s48, m, r, tau) for r in (SC, SH)]; l = [T1(s48, 1e-9, r, tau) for r in (SC, SH)]
    n = (-h[0] / 3 - h[1]) / l[1]; res['F4'] = dict(tau=tau, heavy=h, massless=l, n_star=float(n), n_min_for_pattern=float(-h[1] / l[1]), heavy_min_pair_over_pi=float(2 * m * tau / np.pi))
    # isotropy of the tuned mixture: off-diagonal shear u = (s_y, s_x, 0) must respond like the diagonal shear
    def off(m): E2 = (s48 ** 2).sum(1) + m * m; u = np.stack([s48[:, 1], s48[:, 0], 0 * s48[:, 0]], 1); q = (u ** 2).sum(1) - ((u * s48).sum(1)) ** 2 / E2; return float(np.mean(q / (2 * E2) / np.tan(np.sqrt(E2) * tau)))
    res['F4']['offdiag_shear_over_diag'] = (off(4.) + n * off(1e-9)) / (h[1] + n * l[1]); print(res['F4'])
    res['wall_s'] = round(time.time() - t0, 1); res['platform'] = dict(python=platform.python_version(), numpy=np.__version__, machine=platform.platform())
    Path('results/EX-GC192').mkdir(parents=True, exist_ok=True); Path('results/EX-GC192/EX-GC192_results.json').write_text(json.dumps(res, indent=1)); print('wall', res['wall_s'])
if __name__ == '__main__': main()
