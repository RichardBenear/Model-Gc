"""EX-GC105 separate recomputation for rule W (Whitney / Galerkin): the whole L^3 lattice in real space (no Bloch momenta,
no block indexing), dense M_W(eps) assembled cube by cube from the 1D integrals of phi_0 = 1 - x and phi_1 = x
(re-derived here numerically by quadrature, not from the 1/3, 1/6, 1/2 table), exact square roots, 5-point difference
of the sea energy. Compared with the Stage 2 block route at the same L. Shared: the plan's metric family and G^ab.
Our construction; not LaViolette's Model G and not Chain Theory."""
import itertools, json, sys
from pathlib import Path
import numpy as np
from scipy.linalg import expm
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc104 as X, exgc105 as G
OUT = Path(__file__).resolve().parents[1] / 'results/EX-GC105'; S = X.lat(3)
xg, wg = np.polynomial.legendre.leggauss(4); xg = 0.5 * (xg + 1); wg = 0.5 * wg
phi = [lambda x: 1 - x, lambda x: x]


def w1d(i, Ia, Ib, s, s2):
    fa = (lambda x: 1.0) if i in Ia else phi[s[i]]; fb = (lambda x: 1.0) if i in Ib else phi[s2[i]]
    return float(sum(w * fa(x) * fb(x) for x, w in zip(xg, wg)))


def energy(m, L, e, n, j, eps):
    sites = list(itertools.product(range(L), repeat=3)); SI = {x: i for i, x in enumerate(sites)}; dim = 8 * len(sites)
    idx = lambda x, a: SI[tuple(v % L for v in x)] * 8 + a; d = np.zeros((dim, dim)); M = np.zeros((dim, dim))
    for x in sites:
        for u, l, i, s in S['ups']:
            xp = list(x); xp[i] += 1; d[idx(x, u), idx(xp, l)] += s; d[idx(x, u), idx(x, l)] -= s
    q = 2 * np.pi * j * np.array(n, float) / L
    for y in sites:
        g = X.gexact(S, expm(eps * np.cos(q @ (np.array(y) + 0.5)) * e))
        for a in range(8):
            for b in range(8):
                if S['deg'][a] != S['deg'][b] or g[a, b] == 0: continue
                Ia, Ib = set(S['orient'][a]), set(S['orient'][b])
                for s in S['cells'][a]:
                    for s2 in S['cells'][b]:
                        w = np.prod([w1d(i, Ia, Ib, s, s2) for i in range(3)])
                        M[idx(np.array(y) + s, a), idx(np.array(y) + s2, b)] += g[a, b] * w
    ev, V = np.linalg.eigh(M); Sg = (V * np.sqrt(ev)) @ V.T @ d @ (V / np.sqrt(ev)) @ V.T
    e_ = np.linalg.eigvalsh(Sg + Sg.T + m * np.kron(np.eye(len(sites)), S['Gam'])); return e_[e_ < 0].sum()


def Pi(m, L, e, n, j, h=1e-3):
    E = {k: energy(m, L, e, n, j, k * h) for k in (-2, -1, 0, 1, 2)}
    return (-E[2] + 16 * E[1] - 30 * E[0] + 16 * E[-1] - E[-2]) / (12 * h * h) / (L ** 3 / (2 if j else 1))


if __name__ == '__main__':
    L = 4; m = 0.5; out = {}
    for tk in ('p', 'x'):
        e = np.asarray(X.tt_basis((1, 0, 0), 3)[tk])
        for j in (0, 1):
            a = Pi(m, L, e, (1, 0, 0), j); G.LB = L; b = G.job2(('W', m, tk, j))['Pi']
            out[f'{tk}_j{j}'] = dict(realspace=a, block=b, rel=abs(a / b - 1)); print(tk, j, out[f'{tk}_j{j}'], flush=True)
    (OUT / 'EX-GC105_recompute.json').write_text(json.dumps(out, indent=1) + '\n')
