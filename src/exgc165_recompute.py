"""EX-GC165 separate checks.
G1: Pi(0) vs V''(theta) by finite differences of the closed-form ring energy (EX-GC164 recompute path, own grid).
G3: kernel integrand with explicit 16x16 Whitney-form (Jordan-Wigner Clifford) matrices vs the closed form.
G4: lowest Dirac level by staggered finite-difference diagonalization vs the shooting solver.
"""
import os
for k in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc165 as X
ROOT = Path(__file__).resolve().parents[1]
S0 = json.loads((ROOT / 'results/EX-GC165/exgc165_stage0.json').read_text())
out = {}

# G1
S4, W4 = X.grid4(32, 96)
g1 = []
for r in S0['rows']:
    if r['theta'] < np.pi / 8 - 1e-9:
        continue
    h = 2e-3
    th = r['theta']
    ths = [th - h, th, th + h]
    V = X.V_curve(r['n'], ths, (S4, W4))
    vpp = (V[0] - 2 * V[1] + V[2]) / h ** 2
    g1.append(dict(n=r['n'], theta=th, Pi0=r['Pi0'], Vpp=vpp, rel=abs(vpp / r['Pi0'] - 1)))
out['G1'] = g1

# G3: explicit matrices
sz, sm = np.diag([1., -1.]), np.array([[0., 1.], [0., 0.]])
def op(mu):
    mats = [sz] * mu + [sm] + [np.eye(2)] * (3 - mu)
    o = mats[0]
    for m in mats[1:]:
        o = np.kron(o, m)
    return o           # annihilation a_mu
a = [op(mu) for mu in range(4)]
Gam = np.kron(np.kron(sz, sz), np.kron(sz, sz))
I16 = np.eye(16)
def Kmat(bs):
    return sum(b * ai.conj().T - np.conj(b) * ai for b, ai in zip(bs, a))
rng = np.random.default_rng(165)
g3 = []
for _ in range(40):
    px, Sp, q = rng.uniform(-np.pi, np.pi), rng.uniform(0, 9), rng.uniform(0.005, 0.5)
    t, n, j, th, M = 1.0, int(rng.choice([4, 8])), int(rng.integers(0, 4)), rng.uniform(0.2, np.pi), rng.choice([0., .4, -.5])
    k = (2 * np.pi * j + th) / n
    m1, m2 = M + t * (1 - np.cos(k)), -t * np.sin(k)
    a1, b1 = t * np.sin(k) / n, -t * np.cos(k) / n
    a2, b2 = t * np.cos(k) / n ** 2, t * np.sin(k) / n ** 2
    def A(p):
        return Kmat([X.bfun(p), np.sqrt(Sp), 0, 0]) + m1 * I16 + 1j * m2 * Gam
    X1, X2 = a1 * I16 + 1j * b1 * Gam, a2 * I16 + 1j * b2 * Gam
    Ai, Aq = np.linalg.inv(A(px)), np.linalg.inv(A(px + q))
    mat = (-np.trace(Ai @ X2) + np.trace(Ai @ X1 @ Aq @ X1)).real
    # closed form integrand
    D, Dq = X.E4.d(px) + Sp, X.E4.d(px + q) + Sp
    B = np.real(X.bfun(px) * np.conj(X.bfun(px + q))) + Sp
    mm = m1 * m1 + m2 * m2; u, w = m1 * a1 + m2 * b1, m1 * b1 - m2 * a1
    cf = -16 * (m1 * a2 + m2 * b2) / (D + mm) + 16 * (u * u - w * w - B * (a1 * a1 + b1 * b1)) / ((D + mm) * (Dq + mm))
    g3.append(abs(mat - cf) / max(abs(cf), 1e-300))
out['G3_max_rel'] = max(g3)
# also confirm A^dag A = (D + |mu|^2) I
Ap = Kmat([X.bfun(0.7), np.sqrt(2.0), 0, 0]) + 0.3 * I16 + 0.2j * Gam
out['G3_square_check'] = float(np.abs(Ap.conj().T @ Ap - (X.E4.d(0.7) + 2.0 + 0.13) * I16).max())

# G4: staggered finite-difference Dirac (G at r_i = i h, F at r_{i+1/2}) vs shooting
src = open(Path(__file__).resolve().parent / 'exgc165_bag.py').read()
ns = {'np': np}
exec(src[src.index('def dirac_e0'):src.index('def energy')], ns)
def fd_e0(rmax, mfun, Nr=3000):
    h = rmax / Nr
    rg = h * np.arange(1, Nr + 1); rf = rg - h / 2
    A = np.zeros((Nr, Nr))     # (E - m) G = -(d/dr + 1/r) F  ->  block -(dF + F/r) at G points
    for i in range(Nr):
        A[i, i] += -(1 / h + 1 / (2 * rg[i])) * 0 + (-1 / h) * 0
    # build D1: F (at rf) -> G points: (F_{i+1/2} - F_{i-1/2})/h with F index i <-> rf[i] = rg[i]-h/2
    Dm = np.zeros((Nr, Nr))
    for i in range(Nr):
        Dm[i, i] = -1 / h
        if i + 1 < Nr:
            Dm[i, i + 1] = 1 / h
    Rinv = np.diag(1 / rg)
    C = -(Dm + 0.5 * Rinv @ (np.eye(Nr) + np.eye(Nr, k=1)))      # -(d/dr + 1/r) acting on F, evaluated at G points
    H = np.block([[np.diag(mfun(rg)), C], [C.T, -np.diag(mfun(rg))]])
    ev = np.linalg.eigvalsh(0.5 * (H + H.T))
    return ev[ev > 0].min()
g4 = []
for R, w, mi, mo in [(6., 1., 0.05, 0.8), (10., 2., 0.0, 0.4), (15., 3., 0.02, 0.2)]:
    mfun = lambda r: mo - (mo - mi) / (1 + np.exp((r - R) / w))
    rmax = R + 12 * w + 25 / mo
    r = np.linspace(rmax / 3000, rmax, 3000)
    e_sh = ns['dirac_e0'](r, mfun(r), mo)
    e_fd = fd_e0(rmax, mfun)
    g4.append(dict(R=R, w=w, shoot=e_sh, fd=e_fd, rel=abs(e_fd / e_sh - 1)))
out['G4'] = g4
(ROOT / 'results/EX-GC165/exgc165_recompute.json').write_text(json.dumps(out, indent=1, default=float))
print('G1 max rel', max(g['rel'] for g in g1)); print('G3', out['G3_max_rel'], out['G3_square_check']); print('G4', g4)
