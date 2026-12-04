"""EX-GC102 separate recomputation of kappa_t(0) (not through exgc90/exgc102): the 8x8 Dirac-Kahler Bloch Hamiltonian
built from scratch, H(k) = D(k) + D(k)^+ + m Gamma, D_{tau+e_i, tau} = s_i(tau)(e^{ik_i} - 1). For a uniform N the counted
one-body H(N) = N^2 (D + D^+) + N m Gamma, so dH/dN = 2H - m Gamma and only m Gamma (the mass) creates pairs:
kappa_t(0) = (1/L^3) sum_k sum_{h<0<p} 2 |<p| m Gamma |h>|^2 / (e_p - e_h)^3. c_N = sqrt(K / kappa_t(0)) with K from the
scorer's stored static fit (shared dependency). Our construction; not LaViolette's Model G and not Chain Theory."""
import json, itertools
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
TAUS = list(itertools.product((0, 1), repeat=3)); TI = {t: i for i, t in enumerate(TAUS)}; G = np.diag([(-1.0) ** sum(t) for t in TAUS])
def kt0(L, m):
    ks = 2 * np.pi * np.arange(L) / L; tot = 0.0
    for k in itertools.product(ks, repeat=3):
        D = np.zeros((8, 8), complex)
        for t in TAUS:
            for i in range(3):
                if t[i]: continue
                u = list(t); u[i] = 1; D[TI[tuple(u)], TI[t]] += (-1) ** sum(t[:i]) * (np.exp(1j * k[i]) - 1)
        e, V = np.linalg.eigh(D + D.conj().T + m * G); Mm = V.conj().T @ (m * G) @ V; h, p = e < 0, e > 0
        tot += (2 * np.abs(Mm[np.ix_(h, p)]) ** 2 / (e[p][None, :] - e[h][:, None]) ** 3).sum()
    return tot / L ** 3
res = json.loads((ROOT / 'results/EX-GC102/EX-GC102_results.json').read_text()); out = {}
for m in (0.1, 0.2, 0.5):
    for L in (24, 32):
        k0 = kt0(L, m); K = res['table'][f'{m:g}_{L}']['K']
        out[f'{m:g}_{L}'] = dict(kappa_t0=k0, rel_vs_scorer=k0 / res['table'][f'{m:g}_{L}']['kappa_t0'] - 1, c_N=float(np.sqrt(K / k0)))
        print(m, L, out[f'{m:g}_{L}'], flush=True)
(ROOT / 'results/EX-GC102/EX-GC102_recompute.json').write_text(json.dumps(out, indent=1) + '\n')
