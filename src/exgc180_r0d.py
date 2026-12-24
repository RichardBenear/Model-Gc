"""EX-GC180 R0d (desk): expansion by creating elements in a positive-norm gapped system.
1D staggered-mass fermion ring (hop -1, on-site +-m, half filled), N cells. One new cell (sites A, B) is created in a
chosen local state and joined into the ring between the last and first sites by ramping its two bonds from 0 to 1
(while the old closing bond goes from 1 to 0) over time tau, s(t) = sin^2(pi t / 2 tau). Free fermions: the occupied
single-particle orbitals evolve exactly (midpoint exponential steps). Output: excess energy over the ground state of
the final (N+1)-cell ring. A growing Hilbert space at fixed spacing, as in number = volume. CVM, our construction.
python src/exgc180_r0d.py -> results/EX-GC180/EX-GC180_R0d.json"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ[k] = '1'
import json, time
from pathlib import Path
import numpy as np
from scipy.linalg import expm

def ham(N, m, s):
    n = 2 * N; A, B = n, n + 1; H = np.zeros((n + 2, n + 2))
    for i in range(n + 2): H[i, i] = m if i % 2 == 0 else -m
    for i in range(n - 1): H[i, i + 1] = H[i + 1, i] = -1.0
    H[n - 1, 0] = H[0, n - 1] = -(1 - s); H[A, B] = H[B, A] = -1.0
    H[n - 1, A] = H[A, n - 1] = -s; H[B, 0] = H[0, B] = -s
    return H

def run(N, m, tau, cell_state, dt=0.02):
    H0 = ham(N, m, 0.0); n = 2 * N
    e, V = np.linalg.eigh(H0[:n, :n]); occ = V[:, :N]                 # old ring ground state (N fermions)
    Phi = np.zeros((n + 2, N + 1), complex); Phi[:n, :N] = occ; Phi[n:, N] = cell_state
    steps = max(1, int(round(tau / dt))) if tau > 0 else 0
    for j in range(steps):
        t = (j + 0.5) * tau / steps; s = np.sin(np.pi * t / (2 * tau)) ** 2
        Phi = expm(-1j * ham(N, m, s) * (tau / steps)) @ Phi
    H1 = ham(N, m, 1.0); E = float(np.real(np.trace(Phi.conj().T @ H1 @ Phi)))
    E0 = float(np.linalg.eigvalsh(H1)[:N + 1].sum()); return E - E0

if __name__ == '__main__':
    t0 = time.process_time(); N, m = 32, 0.5
    ec, vc = np.linalg.eigh(np.array([[m, -1.0], [-1.0, -m]])); low = vc[:, 0].astype(complex)
    out = dict(N=N, m=m, cell_ground={}, cell_A_filled={}, random_states={})
    for tau in (0, 1, 2, 4, 8, 16, 32, 64):
        out['cell_ground'][str(tau)] = run(N, m, tau, low); print('ground', tau, out['cell_ground'][str(tau)], flush=True)
    for tau in (0, 4, 16):
        out['cell_A_filled'][str(tau)] = run(N, m, tau, np.array([1, 0], complex))
    rng = np.random.default_rng(20261224)
    for i in range(12):
        v = rng.normal(size=2) + 1j * rng.normal(size=2); v /= np.linalg.norm(v)
        out['random_states'][str(i)] = {str(tau): run(N, m, tau, v) for tau in (0, 8)}
    ts = np.array([16, 32, 64.]); ex = np.array([out['cell_ground'][str(int(t))] for t in ts])
    out['log_slope_16_64'] = float(np.polyfit(np.log(ts), np.log(ex), 1)[0])
    allv = list(out['cell_ground'].values()) + list(out['cell_A_filled'].values()) + [x for d in out['random_states'].values() for x in d.values()]
    out['min_excess'] = float(min(allv)); out['cpu_s'] = time.process_time() - t0
    Path('results/EX-GC180/EX-GC180_R0d.json').write_text(json.dumps(out, indent=1) + '\n')
    print('slope', out['log_slope_16_64'], 'min', out['min_excess'], 'cpu', out['cpu_s'])
