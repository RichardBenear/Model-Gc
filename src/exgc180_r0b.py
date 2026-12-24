"""EX-GC180 R0b (desk): the uniform (minisuperspace) sector from real-time adiabatic response of the space-only counted
Dirac-Kahler sea (GC102 Hamiltonian), lapse N and scale a together: H(t) = N(t) h(a(t)), h(a) = (D + D^+)/a + m Gamma.
Pairs are created only by the part of dH/dt that does not commute with h: N adot dh/da (Ndot h is diagonal: F1).
Second-order adiabatic energy = N^2 adot^2 M_h(a) / N^3 -> L_kin = (1/2) M(a) adot^2 / N, with
M(a) = (1/L^3) sum_k sum_{h<0<p} 2 |<p|dh/da|h>|^2 / (e_p - e_h)^3 per comoving site (PV-weighted, design A),
and potential N E0(a), E0 = (1/L^3) sum_k sum_{e<0} e (PV-weighted sea energy per comoving site).
GR: M(a) = -3 a/(4 pi G), E0 = rho_vac a^3. CVM, our construction.
python src/exgc180_r0b.py -> results/EX-GC180/EX-GC180_R0b.json"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ[k] = '1'
import json, time
from pathlib import Path
import numpy as np
src = Path('src/exgc180_r0.py').read_text().split('def inertia')[0]; ns = {}; exec(src, ns)
hop, GAM = ns['hop'], ns['GAM']

def response(Hh, a, m, chunk=20000):
    """per comoving site: M(a) (dh/da = -Hh/a^2) and sea energy E0(a); also the pair elements of Ndot h (F1)."""
    M = E0 = F1 = 0.0
    for lo in range(0, len(Hh), chunk):
        B = Hh[lo:lo + chunk]; h = B / a + m * GAM
        e, V = np.linalg.eigh(h)
        dA = np.einsum('kai,kab,kbj->kij', V.conj(), -B / a ** 2, V)
        hN = np.einsum('kai,kab,kbj->kij', V.conj(), h, V)        # Ndot part: h in its own eigenbasis
        hole = e < 0; pair = hole[:, :, None] & ~hole[:, None, :]
        d = e[:, None, :] - e[:, :, None]
        M += (2 * np.abs(dA) ** 2 / np.where(d > 0, d, np.inf) ** 3 * pair).sum()
        F1 = max(F1, float((np.abs(hN) * pair).max()))
        E0 += e[hole].sum()
    n = len(Hh); return M / n, E0 / n, F1

BASE = np.arange(1, 7.0)
A = np.array([[x ** p for x in BASE[3:]] for p in (0, 2, 4)]); b = -np.array([sum(x ** p for x in BASE[:3]) for p in (0, 2, 4)])
C = np.r_[np.ones(3), np.linalg.solve(A, b)]
t0 = time.process_time(); out = dict(weights=C.tolist(), runs={})
for L, mu in ((64, 0.05), (48, 0.05)):
    Hh = hop(L)
    ms = mu * BASE; st2 = float(np.sum(C * ms ** 2 * np.log(ms ** 2))); st4 = float(np.sum(C * ms ** 4 * np.log(ms ** 2)))
    Mphys = -2 * st2 / (8 * np.pi ** 2)                     # 2 Dirac fields per site, per physical volume
    for a in (0.8, 0.9, 1.0, 1.1, 1.25):
        R = [response(Hh, a, m) for m in ms]
        M = float(C @ [r[0] for r in R]); E0 = float(C @ [r[1] for r in R]); f1 = max(r[2] for r in R)
        out['runs'][f'L{L}_mu{mu}_a{a}'] = dict(L=L, mu=mu, a=a, M_PV=M, M_cont=a * Mphys, ratio=M / (a * Mphys),
            E0_PV=E0, E0_over_a3=E0 / a ** 3, F1_max_pair_element=f1, G_from_M=-3 * a / (4 * np.pi * M),
            G_sakharov_cont=6 * np.pi / (2 * st2), STr_m2lnm2=st2, STr_m4lnm2=st4)
        print(L, mu, a, M / (a * Mphys), E0 / a ** 3, f1, flush=True)
out['cpu_s'] = time.process_time() - t0
Path('results/EX-GC180/EX-GC180_R0b.json').write_text(json.dumps(out, indent=1) + '\n'); print(out['cpu_s'])
