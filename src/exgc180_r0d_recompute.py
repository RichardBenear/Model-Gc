"""EX-GC180 R0d recompute: the same insertion integrated with an adaptive ODE solver (scipy solve_ivp, DOP853,
rtol 1e-11) for the orbitals instead of midpoint exponential steps, at tau 4, 16, 32, and a 2-cell-smaller and larger
ring (N 24, 48) at tau 16 to check that the excess is a local (N-independent) cost.
python src/exgc180_r0d_recompute.py -> results/EX-GC180/EX-GC180_R0d_recompute.json"""
import json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
import importlib.util
sp = importlib.util.spec_from_file_location('r0d', 'src/exgc180_r0d.py'); R = importlib.util.module_from_spec(sp); sp.loader.exec_module(R)
rec = json.loads(Path('results/EX-GC180/EX-GC180_R0d.json').read_text())
def ode(N, m, tau, v):
    n = 2 * N; e, V = np.linalg.eigh(R.ham(N, m, 0)[:n, :n])
    P = np.zeros((n + 2, N + 1), complex); P[:n, :N] = V[:, :N]; P[n:, N] = v; sh = P.shape
    f = lambda t, y: (-1j * R.ham(N, m, np.sin(np.pi * t / (2 * tau)) ** 2) @ y.reshape(sh)).ravel()
    y = solve_ivp(f, (0, tau), P.ravel(), method='DOP853', rtol=1e-11, atol=1e-12).y[:, -1].reshape(sh)
    H1 = R.ham(N, m, 1.0); return float(np.real(np.trace(y.conj().T @ H1 @ y))) - float(np.linalg.eigvalsh(H1)[:N + 1].sum())
m = 0.5; low = np.linalg.eigh(np.array([[m, -1.0], [-1.0, -m]]))[1][:, 0].astype(complex); out = {}
for tau in (4, 16, 32):
    a = ode(32, m, tau, low); b = rec['cell_ground'][str(tau)]; out[f'N32_tau{tau}'] = dict(ode=a, record=b, rel=a / b - 1)
for N in (24, 48): out[f'N{N}_tau16'] = ode(N, m, 16, low)
Path('results/EX-GC180/EX-GC180_R0d_recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))
