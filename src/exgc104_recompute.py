"""EX-GC104 separate recomputation (not through exgc104's Bloch phases or second-order expansion): Part A, direction [100],
both polarisations, m = 0.2, L = 24. Block route: real space along x, Bloch momenta transverse; the Hodge mass matrix M(eps)
is built exactly for the cube-constant metric exp(eps cos(q(y+1/2)) e) (lumped same-orientation, constant-form cross terms,
as the plan), S = M^(1/2) d M^(-1/2) by exact matrix square roots, and Pi = E''/sd by a 5-point difference in eps.
Shared with the main path: the plan's Hodge definition only (re-implemented here). Our construction; not LaViolette's Model G."""
import itertools, json, time
from pathlib import Path
import numpy as np
from scipy.linalg import expm
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC104'
TAUS = list(itertools.product((0, 1), repeat=3)); TI = {t: i for i, t in enumerate(TAUS)}; DEG = [sum(t) for t in TAUS]
ORI = [tuple(i for i in range(3) if t[i]) for t in TAUS]; GAM = np.array([(-1.0) ** d for d in DEG])
CELLS = [[s for s in itertools.product((0, 1), repeat=3) if all(s[i] == 0 for i in range(3) if t[i])] for t in TAUS]


def formmetric(g):
    gi = np.linalg.inv(g); sq = np.sqrt(np.linalg.det(g)); G = np.zeros((8, 8))
    for a, b in itertools.product(range(8), repeat=2):
        if DEG[a] == DEG[b]: G[a, b] = sq * (np.linalg.det(gi[np.ix_(ORI[a], ORI[b])]) if ORI[a] else 1.0)
    return G


def energy(m, L, e, j, eps):
    q = 2 * np.pi * j / L; Gs = [formmetric(expm(eps * np.cos(q * (y + 0.5)) * e)) for y in range(L)]; n = 8 * L; tot = 0.0
    ks = 2 * np.pi * np.arange(L) / L
    for ky, kz in itertools.product(ks, repeat=2):
        kp = np.array([0.0, ky, kz]); d = np.zeros((n, n), complex); M = np.zeros((n, n), complex)
        for x in range(L):
            for t in TAUS:
                for i in range(3):
                    if t[i]: continue
                    u = list(t); u[i] = 1; s = (-1) ** sum(t[:i]); U = 8 * x + TI[tuple(u)]; Lo = 8 * x + TI[t]
                    if i == 0: d[U, 8 * ((x + 1) % L) + TI[t]] += s; d[U, Lo] -= s
                    else: d[U, Lo] += s * (np.exp(1j * kp[i]) - 1)
        for y in range(L):
            G = Gs[y]
            for a in range(8):
                k = DEG[a]
                for s1 in CELLS[a]:
                    I = 8 * ((y + s1[0]) % L) + a; M[I, I] += G[a, a] / 2 ** (3 - k)
                    for b in range(8):
                        if b == a or DEG[b] != k: continue
                        for s2 in CELLS[b]:
                            M[I, 8 * ((y + s2[0]) % L) + b] += G[a, b] / 4 ** (3 - k) * np.exp(1j * kp @ (np.array(s2) - np.array(s1)))
        w, V = np.linalg.eigh(M); Sg = (V * np.sqrt(w)) @ V.conj().T @ d @ (V / np.sqrt(w)) @ V.conj().T
        ev = np.linalg.eigvalsh(Sg + Sg.conj().T + np.diag(np.tile(m * GAM, L))); tot += ev[ev < 0].sum()
    return tot


def Pi(m, L, e, j, h=1e-3):
    E = {k: energy(m, L, e, j, k * h) for k in (-2, -1, 0, 1, 2)}
    return (-E[2] + 16 * E[1] - 30 * E[0] + 16 * E[-1] - E[-2]) / (12 * h * h) / (L ** 3 / (2 if j else 1))


if __name__ == '__main__':
    import sys
    m, L = 0.2, int(sys.argv[1]) if len(sys.argv) > 1 else 24; t0 = time.process_time(); s2 = 1 / np.sqrt(2)
    T = dict(p=np.diag([0, s2, -s2]), x=np.array([[0, 0, 0], [0, 0, s2], [0, s2, 0]]))
    res = json.loads((OUT / 'EX-GC104_results.json').read_text()) if (OUT / 'EX-GC104_results.json').exists() else None
    out = {}
    for i, k in enumerate(('p', 'x')):
        P = [Pi(m, L, T[k], j) for j in range(4)]; k2 = np.array([(2 * np.pi * j / L) ** 2 for j in (1, 2, 3)])
        X = np.stack([k2, k2 ** 2], 1); K = float(np.linalg.lstsq(X, np.array(P[1:]) - P[0], rcond=None)[0][0])
        rec = [json.loads((OUT / f'records/A_m{m:g}_L{L}_100_j{j}.json').read_text())['Pi'][i][i] for j in range(4)] if (OUT / f'records/A_m{m:g}_L{L}_100_j0.json').exists() else None
        out[k] = dict(Pi=P, K=K, records_Pi=rec, max_abs_diff=(max(abs(a - b) for a, b in zip(P, rec)) if rec else None),
                      K_scorer=(res['partA'][f'{m:g}_{L}_100']['K'][i][i] if res else None))
        print(k, out[k], flush=True)
    out['cpu_s'] = time.process_time() - t0
    if L == 24: (OUT / 'EX-GC104_recompute.json').write_text(json.dumps(out, indent=1) + '\n')
