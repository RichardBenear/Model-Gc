"""EX-GC184 recompute (separate path for Part V). Checks the volume identity U_exp = U_lin + D/2 box by box, with
 - U_lin from the EX-GC182 Amendment 1 / EX-GC183 records (linear path g = I + eps h, eps 0.01, older engines),
 - D = dE0/dlam (g = I + lam diag(1,1,0), lam = 0) from Hellmann-Feynman on eigenvectors with an analytic dW:
   since sqrt(g) = 1 + lam, M scales with lam, so dW = M^-1/2 dK' M^-1/2 + m^2 I - W, with dK' the stiffness built
   from z-gradients only (FEM: d(sqrt g g^-1) = diag(0,0,1)) or from C(2 - (dx^2 + dy^2)/(4 sigma^2)) (kernel),
   dE0 = sum_i <v_i|dW|v_i> / (4 omega_i);
 - U_exp from EX-GC184 Part V. Shared: the box generator (EX-GC182 periodic_random / periodic_grid).
Also recomputes eta_flat for one slab with symplectic eigenvalues of the covariance matrix (not sqrt(X_A P_A)).
python src/exgc184_recompute.py -> results/EX-GC184/EX-GC184_recompute.json"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ[k] = '1'
import json, time, itertools, importlib.util
import numpy as np
from scipy.linalg import eigh
def _load(name, path):
    sp = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
G182 = _load('g182', 'src/exgc182.py'); L = 16; SIG = 1.0

def fem_parts(seed):
    x, P, T = G182.periodic_grid(L) if seed is None else G182.periodic_random(L, seed)
    E = P[:, 1:] - P[:, :1]; vol = np.abs(np.linalg.det(E)) / 6; Gi = np.linalg.inv(E)
    gr = np.concatenate([-Gi.sum(axis=2, keepdims=True), Gi], axis=2)   # (nt, 3, 4): grad of barycentrics
    n = len(x); K = np.zeros((n, n)); Kz = np.zeros((n, n)); M = np.zeros(n)
    for a, b in itertools.product(range(4), repeat=2):
        np.add.at(K, (T[:, a], T[:, b]), vol * np.sum(gr[:, :, a] * gr[:, :, b], axis=1))
        np.add.at(Kz, (T[:, a], T[:, b]), vol * gr[:, 2, a] * gr[:, 2, b])
    for a in range(4): np.add.at(M, T[:, a], vol / 4)
    return x, K, Kz, M

def kernel_parts(seed):
    x, _, _ = G182.periodic_random(L, seed); n = len(x); K = np.zeros((n, n)); Kd = np.zeros((n, n))
    for i in range(n):                                                  # row by row (no full 3-index array)
        d = x - x[i]; d -= L * np.round(d / L); r2 = (d ** 2).sum(1); w = np.exp(-r2 / (4 * SIG ** 2)) / (4 * np.pi * SIG ** 2) ** 1.5
        w[i] = 0; c = w / (2 * SIG ** 2); cd = c * (2 - (d[:, 0] ** 2 + d[:, 1] ** 2) / (4 * SIG ** 2))
        K[i] = -2 * c; K[i, i] = 2 * c.sum(); Kd[i] = -2 * cd; Kd[i, i] = 2 * cd.sum()
    return x, K, Kd, np.ones(n)

def D_of(K, Kd, M, m):
    s = 1 / np.sqrt(M); W = s[:, None] * (K + m * m * np.diag(M)) * s[None, :]
    w, U = eigh(W, driver='evd'); om = np.sqrt(w)
    dW = s[:, None] * Kd * s[None, :] + m * m * np.eye(len(M)) - W
    return float(np.sum(np.einsum('ia,ij,ja->a', U, dW, U) / (4 * om))), w, U

def symp_entropy(x, w, U, M, A):
    s = 1 / np.sqrt(M)                                                  # covariances in the original phi basis
    X = s[:, None] * ((U / np.sqrt(w)) @ U.T / 2) * s[None, :]; P = (1 / s)[:, None] * ((U * np.sqrt(w)) @ U.T / 2) * (1 / s)[None, :]
    XA, PA = X[np.ix_(A, A)], P[np.ix_(A, A)]
    R = np.linalg.cholesky(XA); nu = np.sqrt(np.clip(np.linalg.eigvalsh(R.T @ PA @ R), 0.25, None))
    a, b = nu + 0.5, nu - 0.5; return float(np.sum(a * np.log(a) - np.where(b > 0, b * np.log(np.where(b > 0, b, 1)), 0)))

if __name__ == '__main__':
    t0 = time.process_time(); r182 = json.load(open('results/EX-GC182/EX-GC182_amend1.json'))['runs']
    load = lambda p: json.load(open(f'results/EX-GC183/EX-GC183_{p}.json'))['B']
    new = {p: json.load(open(f'results/EX-GC184/EX-GC184_{p}.json'))['runs'] for p in ('fem_m0.5', 'fem_m1.0', 'kernel_m0.5', 'kernel_m1.0')}
    newE = json.load(open('results/EX-GC184/EX-GC184_Efem_m0.5.json'))['runs']
    cases = [('fem_m0.5', 'grid', None, 0.5, {p: r182['grid_eps0.01'][p]['uni'] / 1e-4 for p in ('cross', 'plus')}),
             ('fem_m0.5', 's0', 20261225, 0.5, {p: r182['random_s0_eps0.01'][p]['uni'] / 1e-4 for p in ('cross', 'plus')}),
             ('fem_m1.0', 's0', 20261225, 1.0, {p: load('fem_m1.0')['s0'][p]['0.01']['uni'] for p in ('cross', 'plus')}),
             ('kernel_m0.5', 's0', 20261225, 0.5, {p: load('kernel_nocut_m0.5')['s0'][p]['0.01']['uni'] for p in ('cross', 'plus')}),
             ('kernel_m1.0', 's0', 20261225, 1.0, {p: load('kernel_nocut_m1.0')['s0'][p]['0.01']['uni'] for p in ('cross', 'plus')})]
    out = {}
    for part, key, seed, m, Ulin in cases:
        x, K, Kd, M = (kernel_parts(seed) if part.startswith('kernel') else fem_parts(seed))
        D, w, U = D_of(K, Kd, M, m); row = dict(D=D)
        for pol in ('cross', 'plus'):
            Ue = new[part][key][pol]['0.01']; row[pol] = dict(U_lin=Ulin[pol], U_exp=Ue, U_exp_pred=Ulin[pol] + D / 2,
                                                         diff=Ue - Ulin[pol] - D / 2, rel_to_D=(Ue - Ulin[pol] - D / 2) / abs(D))
        if part == 'fem_m0.5':
            A = np.mod(x[:, 0] - 0.5, L) < L / 2; S = symp_entropy(x, w, U, M, A)
            row['slab100_c0.5'] = dict(S_recompute=S, S_engine=newE[key]['slab']['100_c0.5']['S'])
        out[f'{part}_{key}'] = row; print(part, key, json.dumps(row)[:300], flush=True)
    out['cpu_s'] = time.process_time() - t0
    json.dump(out, open('results/EX-GC184/EX-GC184_recompute.json', 'w'), indent=1)
