"""EX-GC103 separate recomputation (not through exgc90/exgc103): the uniform stretch (j = 0) in the 8x8 Dirac-Kahler
Bloch Hamiltonian built from scratch, H(k) = sum_i (D_i + D_i^+) + m Gamma, D_i[tau+e_i, tau] = s_i(tau)(e^{ik_i} - 1).
A uniform + stretch weights direction y by e^{-eps/2} and z by e^{+eps/2}: A1 = -1/2 H_y + 1/2 H_z, A2 = 1/4 (H_y + H_z).
kappa_t(0) = (1/L^3) sum_k sum_{h<0<p} 2|<p|A1|h>|^2/(e_p - e_h)^3 and Pi(0) = (1/L^3) sum_k [sum_h <h|A2|h> - 2 sum |A1_hp|^2/(e_p - e_h)].
c_T then uses the scorer's K_T (shared dependency: the static fit over j = 1-3). Our construction; not LaViolette's Model G."""
import json, itertools
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
TAUS = list(itertools.product((0, 1), repeat=3)); TI = {t: i for i, t in enumerate(TAUS)}; G = np.diag([(-1.0) ** sum(t) for t in TAUS])
def uniform(L, m):
    ks = 2 * np.pi * np.arange(L) / L; kt = Pi = 0.0
    for k in itertools.product(ks, repeat=3):
        Hd = []
        for i in range(3):
            D = np.zeros((8, 8), complex)
            for t in TAUS:
                if t[i]: continue
                u = list(t); u[i] = 1; D[TI[tuple(u)], TI[t]] += (-1) ** sum(t[:i]) * (np.exp(1j * k[i]) - 1)
            Hd.append(D + D.conj().T)
        e, V = np.linalg.eigh(Hd[0] + Hd[1] + Hd[2] + m * G); h, p = e < 0, e > 0
        A1 = V.conj().T @ (-0.5 * Hd[1] + 0.5 * Hd[2]) @ V; A2 = np.real(np.diag(V.conj().T @ (0.25 * (Hd[1] + Hd[2])) @ V))
        a2 = np.abs(A1[np.ix_(h, p)]) ** 2; Dl = e[p][None, :] - e[h][:, None]
        kt += (2 * a2 / Dl ** 3).sum(); Pi += A2[h].sum() - (2 * a2 / Dl).sum()
    return kt / L ** 3, Pi / L ** 3
res = json.loads((ROOT / 'results/EX-GC103/EX-GC103_results.json').read_text())['table']; out = {}
for m in (0.2, 0.5):
    for L in (24, 32):
        kt, Pi = uniform(L, m); t = res[f'{m:g}_{L}']
        out[f'{m:g}_{L}'] = dict(kappa_t0=kt, rel_kt=kt / t['kappa_t0'] - 1, Pi0=Pi, rel_Pi0=Pi / t['Pi0'] - 1, c_T=float(np.sqrt(t['K_T'] / kt)))
        print(m, L, out[f'{m:g}_{L}'], flush=True)
(ROOT / 'results/EX-GC103/EX-GC103_recompute.json').write_text(json.dumps(out, indent=1) + '\n')
