"""EX-GC182 (exploratory desk): does the substrate's induced gravitational stiffness match its entanglement,
1/(4G) = eta (Jacobson's induced-gravity identity), on the random substrate of EX-GC181?
Same field as EX-GC181: one positive-norm scalar, m 0.5, unit point density, P1 finite elements with lumped mass.
Periodic box of side L (Poisson points, periodic Delaunay via 3x3x3 images, a tet kept where its centroid lies in the
box). Metric enters per tet at its centroid: K_ab = vol sqrt(g) grad(lam_a)^T g^-1 grad(lam_b), M_a = sum vol sqrt(g)/4.
Vacuum energy E0 = 1/2 sum sqrt(eig W), W = M^-1/2 (K + m^2 M) M^-1/2.
TT ripple along z: cross h_xy = h_yx = eps f(z), plus h_xx = -h_yy = eps f(z), f = cos(kz) or sin(kz), k = 2 pi n / L;
uniform strain f = 1. E2 = [E0(eps) + E0(-eps) - 2 E0(0)] / 2 (the eps^2 coefficient times eps^2).
Einstein-Hilbert (static, lapse 1): E_vac contains -(1/16 pi G) int sqrt(g) R = +(1/64 pi G) int (d h_ij)^2, so for
either polarisation and either phase E2 = (1/64 pi G) eps^2 k^2 V (+ a k-independent term A and k^4 terms).
Phase pair P(k) = E2(cos) + E2(sin) - E2(uniform) = E2_cos + E2_sin - E2_uni removes placement noise (GC147); with
E2_f = A eps^2 V/2 (1 for uniform) ... fitted as P(k)/(eps^2 V) = A' + B k^2 + C k^4, 1/(4G) = 16 pi B.
Cubic-grid contrast: Kuhn (Freudenthal) tets on the unit grid (P1 = the 7-point Laplacian when flat).
CVM project, our construction.   python src/exgc182.py run -> results/EX-GC182/EX-GC182_results.json"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ[k] = os.environ.get('GC182_THREADS', '1')
import sys, json, time, itertools
from pathlib import Path
import numpy as np
from scipy.spatial import Delaunay

def periodic_random(L, seed):
    rng = np.random.default_rng(seed); n = rng.poisson(L ** 3); x = rng.random((n, 3)) * L
    sh = np.array(list(itertools.product((-1, 0, 1), repeat=3))) * L
    X = (x[None] + sh[:, None]).reshape(-1, 3); T = Delaunay(X).simplices
    c = X[T].mean(axis=1); keep = np.all((c >= 0) & (c < L), axis=1); T = T[keep]
    return x, X[T], T % n                                                # points, tet coordinates (unwrapped), indices

def periodic_grid(L):
    g = np.array(list(itertools.product(range(L), repeat=3))); idx = lambda p: (p[..., 0] % L) * L * L + (p[..., 1] % L) * L + p[..., 2] % L
    tets = []
    for perm in itertools.permutations(range(3)):                       # Kuhn: 6 tets per cube along monotone paths
        path = [np.zeros(3, int)]
        for a in perm: q = path[-1].copy(); q[a] += 1; path.append(q)
        tets.append(np.array(path))
    P = (g[:, None, None, :] + np.array(tets)[None]).reshape(-1, 4, 3).astype(float)
    return g.astype(float), P, idx(P.astype(int))

def prep(P):
    E = P[:, 1:] - P[:, :1]; vol = np.abs(np.linalg.det(E)) / 6; Gi = np.linalg.inv(E)
    g = np.concatenate([-Gi.sum(axis=2, keepdims=True), Gi], axis=2)    # (nt, 3, 4)
    return vol, g, P.mean(axis=1)

def E0(n, T, vol, grad, cen, m, eps, pol, f, k):
    ph = np.ones(len(cen)) if f == 'uni' else (np.cos if f == 'cos' else np.sin)(k * cen[:, 2])
    h = np.zeros((len(cen), 3, 3))
    if pol == 'cross': h[:, 0, 1] = h[:, 1, 0] = eps * ph
    else: h[:, 0, 0] = eps * ph; h[:, 1, 1] = -eps * ph
    gm = np.eye(3)[None] + h; sg = np.sqrt(np.linalg.det(gm)); gi = np.linalg.inv(gm)
    loc = np.einsum('tia,tij,tjb->tab', grad, gi, grad) * (vol * sg)[:, None, None]
    K = np.zeros((n, n))
    for a in range(4):
        for b in range(4): np.add.at(K, (T[:, a], T[:, b]), loc[:, a, b])
    M = np.zeros(n); np.add.at(M, T.ravel(), np.repeat(vol * sg / 4, 4))
    s = 1 / np.sqrt(M); W = s[:, None] * (K + m * m * np.diag(M)) * s[None, :]
    return 0.5 * float(np.sum(np.sqrt(np.clip(np.linalg.eigvalsh(W), 0, None))))

def sample(x, P, T, L, m, eps, ns=(1, 2), pols=('cross', 'plus')):
    vol, grad, cen = prep(P); n = len(x); e0 = E0(n, T, vol, grad, cen, m, 0.0, 'cross', 'uni', 0)
    E2 = lambda pol, f, k: (E0(n, T, vol, grad, cen, m, eps, pol, f, k) + E0(n, T, vol, grad, cen, m, -eps, pol, f, k) - 2 * e0) / 2
    out = dict(n=n, V=float(vol.sum()), E0=e0)
    for pol in pols:
        u = E2(pol, 'uni', 0); out[pol] = dict(uni=u)
        for nn in ns:
            k = 2 * np.pi * nn / L; c, s_ = E2(pol, 'cos', k), E2(pol, 'sin', k)
            out[pol][str(nn)] = dict(k=k, cos=c, sin=s_, P=c + s_ - u)
    return out

if __name__ == '__main__' and sys.argv[1:] == ['time']:
    for L in (12, 16):
        t = time.process_time(); x, P, T = periodic_random(L, 1); vol, grad, cen = prep(P)
        E0(len(x), T, vol, grad, cen, 0.5, 0.0, 'cross', 'uni', 0)
        print(L, len(x), 'one E0 s', round(time.process_time() - t, 1), 'vol/L^3', vol.sum() / L ** 3, flush=True)
    x, P, T = periodic_grid(8); vol, grad, cen = prep(P); print('grid vol', vol.sum(), 'n', len(x), len(T))

PLAN = dict(L=16, m=0.5, eps=0.02, n_random=6, seed0=20261225, stop_core_h=1.5,
            eta_EXGC181=dict(random=0.0330, grid={'100': 0.0185, '110': 0.0241, '111': 0.0236}))
if __name__ == '__main__' and sys.argv[1:] == ['run']:
    o = Path('results/EX-GC182'); o.mkdir(parents=True, exist_ok=True); f = o / 'EX-GC182_results.json'
    res = json.loads(f.read_text()) if f.exists() else dict(plan=PLAN, runs={}, cpu_s=0.0)
    t0 = time.process_time(); base = res['cpu_s']
    def save(): res['cpu_s'] = base + time.process_time() - t0; f.write_text(json.dumps(res, indent=1) + '\n')
    jobs = [('grid', None)] + [(f'random_s{i}', PLAN['seed0'] + i) for i in range(PLAN['n_random'])]
    for key, seed in jobs:
        if key in res['runs']: continue
        if (base + time.process_time() - t0) / 3600 > PLAN['stop_core_h']: print('in-run stop'); break
        x, P, T = periodic_grid(PLAN['L']) if seed is None else periodic_random(PLAN['L'], seed)
        res['runs'][key] = dict(seed=seed, **sample(x, P, T, PLAN['L'], PLAN['m'], PLAN['eps'])); save(); print(key, flush=True)
    save(); print('done', res['cpu_s'])

# Amendment 1 (post hoc, after the frozen score; see the note): eps extrapolation. The large uniform (fixed-mesh) term
# leaves an eps^4 remainder in the phase pair that is k-independent; Richardson P0 = (4 P(eps/2) - P(eps)) / 3 per eps^2.
AMEND = dict(eps_all=0.01, eps_extra=0.005, extra_runs=('grid', 'random_s0'))
if __name__ == '__main__' and sys.argv[1:] == ['amend']:
    f0 = Path('results/EX-GC182/EX-GC182_results.json'); base_res = json.loads(f0.read_text())
    f = Path('results/EX-GC182/EX-GC182_amend1.json'); res = json.loads(f.read_text()) if f.exists() else dict(amend=AMEND, runs={}, cpu_s=0.0)
    t0 = time.process_time(); b0 = res['cpu_s']
    def save(): res['cpu_s'] = b0 + time.process_time() - t0; f.write_text(json.dumps(res, indent=1) + '\n')
    jobs = [(k, AMEND['eps_all']) for k in base_res['runs']] + [(k, AMEND['eps_extra']) for k in AMEND['extra_runs']]
    for key, eps in jobs:
        kk = f'{key}_eps{eps}'
        if kk in res['runs']: continue
        seed = base_res['runs'][key]['seed']
        x, P, T = periodic_grid(PLAN['L']) if seed is None else periodic_random(PLAN['L'], seed)
        res['runs'][kk] = dict(seed=seed, eps=eps, **sample(x, P, T, PLAN['L'], PLAN['m'], eps)); save(); print(kk, flush=True)
    save(); print('done', res['cpu_s'])
