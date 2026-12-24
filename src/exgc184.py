"""EX-GC184 (exploratory desk): split EX-GC182/183's uniform term into a volume part and a genuine shear part, and
measure entanglement per area without a rim fit.  Codex review of EX-GC183, section 5.
Part V (volume control): the uniform strain of EX-GC182/183 was g = I + eps h, so det g = 1 - eps^2 at second order
(both TT polarisations): it mixes a change of proper volume (at fixed point number) with a pure shear. Here the same
uniform strain is applied along the volume-preserving path g = exp(eps h) (det g = 1 exactly):
  cross: g = I + sinh(eps) X + (cosh(eps) - 1) diag(1,1,0),  X = e_x e_y^T + e_y e_x^T;   plus: diag(e^eps, e^-eps, 1).
U_exp = [E0(eps) + E0(-eps) - 2 E0(0)] / (2 eps^2) is then a pure shear response (graviton-mass type) at fixed volume.
Identity used by the recompute: exp(eps h) = I + eps h + (eps^2/2) diag(1,1,0) + O(eps^3), so
  U_lin = U_exp - D/2,  D = dE0/dlam for g = I + lam diag(1,1,0) at lam = 0 (a volume change, d ln sqrt g = lam).
Part E (flat cuts): entanglement of a periodic slab {(n.x - c) mod L < L/2}, n = (1,0,0), (1,1,0), (1,1,1), in the
same L 16 boxes used for the stiffness (seeds 20261225 + s); boundary = two planes of total area 2 L^2 |n|; no rim.
Substrates: P1 FEM with lumped mass on periodic Poisson-Delaunay (EX-GC182), Kuhn grid (EX-GC182), mesh-free Gaussian
kernel with no cutoff (EX-GC183 Amendment 1). CVM project, our construction.
python src/exgc184.py run <part>  -> results/EX-GC184/EX-GC184_<part>.json"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ[k] = '1'
import sys, json, time, importlib.util
from pathlib import Path
import numpy as np
def _load(name, path):
    sp = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
G182 = _load('g182', 'src/exgc182.py')
L = 16; SIG = 1.0; SEED_B = 20261225
NORM = {'100': (1, 0, 0), '110': (1, 1, 0), '111': (1, 1, 1)}; OFFS = (0.5, 4.5)

def g_uniform(path, pol, eps):
    if path == 'lin':
        h = np.zeros((3, 3))
        if pol == 'cross': h[0, 1] = h[1, 0] = 1
        else: h[0, 0], h[1, 1] = 1, -1
        return np.eye(3) + eps * h
    if path == 'vol': return np.diag([1 + eps, 1 + eps, 1.0])          # D direction
    if pol == 'cross':
        g = np.eye(3) + (np.cosh(eps) - 1) * np.diag([1.0, 1, 0]); g[0, 1] = g[1, 0] = np.sinh(eps); return g
    return np.diag([np.exp(eps), np.exp(-eps), 1.0])

def fem_KM(n, T, vol, grad, g):
    sg = np.sqrt(np.linalg.det(g)); gi = np.linalg.inv(g)
    loc = np.einsum('tia,ij,tjb->tab', grad, gi, grad) * (vol * sg)[:, None, None]
    K = np.zeros((n, n))
    for a in range(4):
        for b in range(4): np.add.at(K, (T[:, a], T[:, b]), loc[:, a, b])
    M = np.zeros(n); np.add.at(M, T.ravel(), np.repeat(vol * sg / 4, 4)); return K, M

def kernel_KM(x, g):                                                    # EX-GC183 kernel, no cutoff, constant metric
    d = x[None] - x[:, None]; d -= L * np.round(d / L)
    q = np.einsum('ija,ab,ijb->ij', d, g, d)
    W = np.exp(-q / (4 * SIG ** 2)) / (4 * np.pi * SIG ** 2) ** 1.5; np.fill_diagonal(W, 0)
    mu = np.full(len(x), np.sqrt(np.linalg.det(g)))
    C = mu[:, None] * mu[None] * W / (2 * SIG ** 2); K = -2 * C; K[np.diag_indices(len(x))] = 2 * C.sum(axis=1)
    return K, mu

def Wmat(K, M, m):
    s = 1 / np.sqrt(M); return s[:, None] * (K + m * m * np.diag(M)) * s[None, :]

def E0(KM, m): return 0.5 * float(np.sum(np.sqrt(np.clip(np.linalg.eigvalsh(Wmat(*KM, m)), 0, None))))

def substrate(kind, s):
    if kind == 'grid': x, P, T = G182.periodic_grid(L)
    else: x, P, T = G182.periodic_random(L, SEED_B + s)
    if kind == 'kernel': return x, (lambda g: kernel_KM(x, g)), float(L ** 3)
    vol, grad, cen = G182.prep(P); return x, (lambda g: fem_KM(len(x), T, vol, grad, g)), float(vol.sum())

def partV(kind, s, m, epss):
    x, KMf, V = substrate(kind, s); e0 = E0(KMf(np.eye(3)), m); out = dict(n=len(x), V=V, E0=e0)
    for pol in ('cross', 'plus'):
        out[pol] = {str(e): (E0(KMf(g_uniform('exp', pol, e)), m) + E0(KMf(g_uniform('exp', pol, -e)), m) - 2 * e0) / (2 * e * e) for e in epss}
    return out

def slab_entropies(x, K, M, m):
    s = 1 / np.sqrt(M); W = s[:, None] * (K + m * m * np.diag(M)) * s[None, :]
    w, U = np.linalg.eigh(W); w = np.clip(w, 1e-300, None)
    X = (U / np.sqrt(w)) @ U.T / 2; Pm = (U * np.sqrt(w)) @ U.T / 2; out = {}
    for k, nv in NORM.items():
        u = x @ np.array(nv, float); area = 2 * L * L * np.linalg.norm(nv)
        for c in OFFS:
            A = np.mod(u - c, L) < L / 2
            ev = np.linalg.eigvals(X[np.ix_(A, A)] @ Pm[np.ix_(A, A)]).real
            nu = np.sqrt(np.clip(ev, 0.25, None)); a, b = nu + 0.5, nu - 0.5
            S = float(np.sum(a * np.log(a) - np.where(b > 0, b * np.log(np.where(b > 0, b, 1)), 0)))
            out[f'{k}_c{c}'] = dict(S=S, area=area, nA=int(A.sum()), S_per_area=S / area)
    return out

def partE(kind, s, m):
    x, KMf, V = substrate(kind, s); K, M = KMf(np.eye(3)); return dict(n=len(x), slab=slab_entropies(x, K, M, m))

PLAN = dict(L=L, eps_fem=(0.01,), eps_kernel=(0.01, 0.005), stop_core_h_per_part=0.25,
            V={'fem_m0.5': ('fem', 0.5, ['grid'] + list(range(6))), 'fem_m1.0': ('fem', 1.0, [0, 1, 2]),
               'kernel_m0.5': ('kernel', 0.5, [0, 1, 2]), 'kernel_m1.0': ('kernel', 1.0, [0, 1, 2])},
            E={'Efem_m0.5': ('fem', 0.5, ['grid'] + list(range(6))), 'Efem_m1.0': ('fem', 1.0, [0, 1, 2]),
               'Ekernel_m0.5': ('kernel', 0.5, [0, 1, 2]), 'Ekernel_m1.0': ('kernel', 1.0, [0, 1, 2])})

if __name__ == '__main__' and sys.argv[1] == 'time':
    t = time.process_time(); x, KMf, V = substrate(sys.argv[2], 0); KM = KMf(np.eye(3)); t1 = time.process_time() - t
    print('build', round(t1, 1), 'E0', E0(KM, 0.5), 's', round(time.process_time() - t - t1, 1), flush=True)

if __name__ == '__main__' and sys.argv[1] == 'run':
    part = sys.argv[2]; o = Path('results/EX-GC184'); o.mkdir(parents=True, exist_ok=True); f = o / f'EX-GC184_{part}.json'
    spec = PLAN['V'].get(part) or PLAN['E'][part]; kind, m, boxes = spec
    res = json.loads(f.read_text()) if f.exists() else dict(part=part, kind=kind, m=m, runs={}, cpu_s=0.0)
    t0 = time.process_time(); base = res['cpu_s']
    def save(): res['cpu_s'] = base + time.process_time() - t0; f.write_text(json.dumps(res, indent=1) + '\n')
    for b in boxes:
        key = 'grid' if b == 'grid' else f's{b}'; kk = 'grid' if b == 'grid' else kind
        if key in res['runs']: continue
        if (base + time.process_time() - t0) / 3600 > PLAN['stop_core_h_per_part']: print('in-run stop'); break
        s = 0 if b == 'grid' else b
        if part in PLAN['V']: r = partV(kk, s, m, PLAN['eps_kernel'] if kind == 'kernel' else PLAN['eps_fem'])
        else: r = partE(kk, s, m)
        res['runs'][key] = dict(seed=None if b == 'grid' else SEED_B + b, **r); save(); print(part, key, flush=True)
    save(); print('done', part, res['cpu_s'])
