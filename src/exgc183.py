"""EX-GC183 (exploratory desk): does EX-GC182's factor (entanglement x 4G = 1.94) survive when the substrate has no
mesh memory, and at a second mass?
Mesh-free ("rebuilt") substrate: the same Poisson points (density 1); couplings depend only on current metric
distances, so nothing is remembered when the geometry changes (the limit of rebuilding the network every time):
  energy 1/2 sum_ij mu_i mu_j W_ij (phi_i - phi_j)^2 / (2 sigma^2) + 1/2 m^2 sum mu_i phi_i^2,
  W_ij = (4 pi sigma^2)^-3/2 exp(-d_ij^2 / 4 sigma^2), d^2 = delta^T g(mid) delta, mu_i = sqrt(g(x_i)) / density,
which tends to int sqrt(g) (|grad phi|_g^2 + m^2 phi^2) (point-cloud Laplace-Beltrami). sigma 1.0, cutoff 5 sigma (3.5 sigma lost 30% of the second moment: Laplacian check 0.112 vs 0.160).
Entropy per area: half-ball cuts as EX-GC181 ([100], [111]); induced stiffness: TT ripples as EX-GC182, periodic box
L 16, eps 0.01 and 0.005 with Richardson built in. Also the FEM substrate of EX-GC181/182 at m 1.0.
CVM project, our construction.
python src/exgc183.py run <part>   (parts: kernel_m0.5, kernel_m1.0, fem_m1.0) -> results/EX-GC183/EX-GC183_<part>.json"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ[k] = '1'
import sys, json, time, importlib.util
from pathlib import Path
import numpy as np
def _load(name, path):
    sp = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
G181 = _load('g181', 'src/exgc181.py'); G182 = _load('g182', 'src/exgc182.py')
SIG = 1.0; CUT = float(os.environ.get('GC183_CUT', '5.0'))   # Amendment 1: 'inf' removes the hard cutoff

def kernel_KM(x, box=None, eps=0.0, pol='cross', f='uni', k=0.0):
    d = x[None] - x[:, None]                                            # d[i, j] = x_j - x_i
    if box is not None: d -= box * np.round(d / box)
    mid = x[:, None, 2] + d[..., 2] / 2
    ph = np.ones_like(mid) if f == 'uni' else (np.cos if f == 'cos' else np.sin)(k * mid)
    if pol == 'cross': q = d[..., 0] ** 2 + d[..., 1] ** 2 + d[..., 2] ** 2 + 2 * eps * ph * d[..., 0] * d[..., 1]
    else: q = d[..., 0] ** 2 * (1 + eps * ph) + d[..., 1] ** 2 * (1 - eps * ph) + d[..., 2] ** 2
    W = np.exp(-q / (4 * SIG ** 2)) / (4 * np.pi * SIG ** 2) ** 1.5; W[q > (CUT * SIG) ** 2] = 0; np.fill_diagonal(W, 0)
    phs = np.ones(len(x)) if f == 'uni' else (np.cos if f == 'cos' else np.sin)(k * x[:, 2])
    mu = np.sqrt(1 - (eps * phs) ** 2)                                  # sqrt(det g) for both polarisations
    C = mu[:, None] * mu[None] * W / (2 * SIG ** 2)                     # pair coupling: 1/2 sum_ij C_ij (phi_i - phi_j)^2
    K = -2 * C; K[np.diag_indices(len(x))] = 2 * C.sum(axis=1)          # phi^T K phi = sum_ij C_ij (phi_i - phi_j)^2
    return K, mu                                                        # energy = 1/2 phi^T K phi

def W_of(K, M, m):
    s = 1 / np.sqrt(M); return s[:, None] * (K + m * m * np.diag(M)) * s[None, :]

def kernel_entropy(R, seed, m):
    x = G181.random_ball(R, seed); K, M = kernel_KM(x)
    return G181.entropies(x, K, M, m, normals={k: G181.NORMALS[k] for k in ('100', '111')})

def kernel_E0(x, L, m, eps, pol, f, k):
    K, M = kernel_KM(x, box=L, eps=eps, pol=pol, f=f, k=k)
    return 0.5 * float(np.sum(np.sqrt(np.clip(np.linalg.eigvalsh(W_of(K, M, m)), 0, None))))

def stiffness(E0fun, L, epss=(0.01, 0.005), ns=(1, 2), pols=('cross', 'plus')):
    e0 = E0fun(0.0, 'cross', 'uni', 0.0); out = dict(E0=e0)
    for pol in pols:
        d = {}
        for eps in epss:
            E2 = lambda f, k: (E0fun(eps, pol, f, k) + E0fun(-eps, pol, f, k) - 2 * e0) / 2
            u = E2('uni', 0.0); dd = dict(uni=u / eps ** 2)
            for nn in ns:
                k = 2 * np.pi * nn / L; dd[str(nn)] = dict(k=k, P=(E2('cos', k) + E2('sin', k) - u) / eps ** 2)
            d[str(eps)] = dd
        out[pol] = d
    return out

PARTS = {'kernel_m0.5': ('kernel', 0.5), 'kernel_m1.0': ('kernel', 1.0), 'fem_m1.0': ('fem', 1.0),
         'kernel_nocut_m0.5': ('kernel', 0.5), 'kernel_nocut_m1.0': ('kernel', 1.0)}   # nocut parts: Amendment 1, run with GC183_CUT=inf
PLAN = dict(L=16, ent_samples={8: 6, 10: 4, 12: 3}, B_samples=3, seed_ent=20261224, seed_B=20261225, stop_core_h_per_part=0.65)
if __name__ == '__main__' and sys.argv[1] == 'time':
    t = time.process_time(); x = G181.random_ball(10, 1); K, M = kernel_KM(x); G181.entropies(x, K, M, 0.5); print('kernel ent R10', time.process_time() - t)
    x, _, _ = G182.periodic_random(16, 1); t = time.process_time(); kernel_E0(x, 16, 0.5, 0.01, 'cross', 'cos', 0.39); print('kernel E0 L16', time.process_time() - t)
    xb = G181.random_ball(10, 1); K, M = kernel_KM(xb); r = np.linalg.norm(xb, axis=1) < 6
    f = np.cos(0.4 * xb[:, 0]); print('Laplacian check (interior): Kf/(M f) vs k^2 = 0.16:', float(np.median((K @ f)[r & (np.abs(f) > 0.5)] / (M * f)[r & (np.abs(f) > 0.5)])))
if __name__ == '__main__' and sys.argv[1] == 'run':
    part = sys.argv[2]; kind, m = PARTS[part]; L = PLAN['L']
    if 'nocut' in part:
        assert CUT == float('inf'); PLAN.update(ent_samples={8: 3, 10: 2}, stop_core_h_per_part=0.32)
    o = Path('results/EX-GC183'); o.mkdir(parents=True, exist_ok=True); fpath = o / f'EX-GC183_{part}.json'
    res = json.loads(fpath.read_text()) if fpath.exists() else dict(part=part, kind=kind, m=m, plan={k: (v if not isinstance(v, dict) else {str(a): b for a, b in v.items()}) for k, v in PLAN.items()}, ent={}, B={}, cpu_s=0.0)
    t0 = time.process_time(); b0 = res['cpu_s']
    def save(): res['cpu_s'] = b0 + time.process_time() - t0; fpath.write_text(json.dumps(res, indent=1) + '\n')
    def over(): return (b0 + time.process_time() - t0) / 3600 > PLAN['stop_core_h_per_part']
    for s in range(PLAN['B_samples']):
        key = f's{s}'
        if key in res['B']: continue
        if over(): print('in-run stop'); save(); sys.exit()
        seed = PLAN['seed_B'] + s
        if kind == 'kernel':
            x, _, _ = G182.periodic_random(L, seed); fun = lambda eps, pol, f, k: kernel_E0(x, L, m, eps, pol, f, k); V = float(L ** 3); n = len(x)
        else:
            x, P, T = G182.periodic_random(L, seed); vol, grad, cen = G182.prep(P); n = len(x); V = float(vol.sum())
            fun = lambda eps, pol, f, k: G182.E0(n, T, vol, grad, cen, m, eps, pol, f, k)
        res['B'][key] = dict(seed=seed, n=n, V=V, **stiffness(fun, L)); save(); print('B', key, flush=True)
    for R, ns in PLAN['ent_samples'].items():
        for s in range(ns):
            key = f'R{R}_s{s}'
            if key in res['ent']: continue
            if over(): print('in-run stop'); save(); sys.exit()
            seed = PLAN['seed_ent'] + 1000 * R + s
            if kind == 'kernel': S = kernel_entropy(R, seed, m)
            else:
                x = G181.random_ball(R, seed); K, M = G181.fem(x); S = G181.entropies(x, K, M, m, normals={k: G181.NORMALS[k] for k in ('100', '111')})
            res['ent'][key] = dict(R=R, seed=seed, S=S); save(); print('ent', key, flush=True)
    save(); print('done', res['cpu_s'])
