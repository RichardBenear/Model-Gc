"""EX-GC180 R0 (desk): Born-Oppenheimer (adiabatic) inertia of a uniform spatial scale change a in the space-only
counted Dirac-Kahler sea (the GC102 8x8 Bloch Hamiltonian), H(a) = (1/a)(D + D^+) + m Gamma.
At a = 1, dH/da = -(H - m Gamma), so its pair (hole -> particle) matrix elements are those of m Gamma, and the adiabatic
inertia per site is M(m) = (1/L^3) sum_k sum_{h<0<p} 2 |<p| m Gamma |h>|^2 / (e_p - e_h)^3  (>= 0 for every flavour;
the same integrand as GC102's kappa_t(0)). PV-weighted over design A (masses mu x 1..6, weights STr m^0,2,4 = 0).
Continuum (per 4-component Dirac field): M = (m^2/4 pi^2)(ln(2 Lambda/m) - 4/3), so the PV sum is
-STr m^2 ln m^2 / (8 pi^2) per Dirac field; GR's scale-factor kinetic term with the Sakharov G of the same fields
(1/16 pi G = STr m^2 ln m^2 / 96 pi^2 per Dirac field) is L = -(3/8 pi G) adot^2 = -STr m^2 ln m^2/(16 pi^2) adot^2,
i.e. M_GR = -STr m^2 ln m^2 / (8 pi^2): identical. The DK sea has n_D = 2 Dirac fields per site (checked by the slope).
CVM, our construction.   python src/exgc180_r0.py -> results/EX-GC180/EX-GC180_R0.json"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ[k] = '1'
import itertools, json, time
from pathlib import Path
import numpy as np
TAUS = list(itertools.product((0, 1), repeat=3)); TI = {t: i for i, t in enumerate(TAUS)}
GAM = np.diag([(-1.0) ** sum(t) for t in TAUS])

def hop(L):
    ks = 2 * np.pi * np.arange(L) / L; K = np.array(list(itertools.product(ks, repeat=3)))
    D = np.zeros((len(K), 8, 8), complex)
    for t in TAUS:
        for i in range(3):
            if t[i]: continue
            u = list(t); u[i] = 1; D[:, TI[tuple(u)], TI[t]] += (-1) ** sum(t[:i]) * (np.exp(1j * K[:, i]) - 1)
    return D + np.conj(np.transpose(D, (0, 2, 1)))

def inertia(Hh, m, chunk=20000):
    tot = 0.0
    for lo in range(0, len(Hh), chunk):
        e, V = np.linalg.eigh(Hh[lo:lo + chunk] + m * GAM)
        Mm = np.einsum('kai,ab,kbj->kij', V.conj(), m * GAM, V)
        h = e < 0; d = e[:, None, :] - e[:, :, None]          # d[k, i, j] = e_j - e_i
        w = 2 * np.abs(Mm) ** 2 / np.where(d > 0, d, np.inf) ** 3
        tot += (w * (h[:, :, None] & ~h[:, None, :])).sum()
    return tot / len(Hh)

t0 = time.process_time(); out = dict(per_flavour={}, design_A={})
BASE = np.arange(1, 7.0)
A = np.array([[m ** e for m in BASE[3:]] for e in (0, 2, 4)]); b = -np.array([sum(m ** e for m in BASE[:3]) for e in (0, 2, 4)])
C = np.r_[np.ones(3), np.linalg.solve(A, b)]
for L in (48, 64, 96):
    Hh = hop(L)
    for mu in (0.1, 0.05, 0.025):
        if mu * L < 2.4: continue                              # lightest Compton length must fit the box
        Ms = np.array([inertia(Hh, mu * j) for j in BASE]); M = M = float(C @ Ms)
        st = float(np.sum(C * (mu * BASE) ** 2 * np.log((mu * BASE) ** 2)))
        MGR = -2 * st / (8 * np.pi ** 2)
        out['design_A'][f'mu{mu}_L{L}'] = dict(M_PV=M, M_GR_continuum=MGR, ratio=M / MGR, per_flavour=Ms.tolist(), STr_m2lnm2=st)
        print(L, mu, M, MGR, M / MGR, flush=True)
    for m in (0.02, 0.04, 0.08):
        out['per_flavour'][f'm{m}_L{L}'] = inertia(Hh, m) / m ** 2
out['cpu_s'] = time.process_time() - t0
o = Path('results/EX-GC180'); (o / 'EX-GC180_R0.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out['per_flavour'], indent=1), out['cpu_s'])
