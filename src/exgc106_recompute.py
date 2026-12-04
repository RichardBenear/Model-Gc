"""EX-GC106 recompute (separate path): exact real-space W action / energy for a plane-wave metric, exact M(eps) from a
per-cube entry table (not the factorised Bloch builder), exact matrix square roots, 5-point second difference in eps;
compared with the Bloch perturbative engine (respE / respH). Also refits Part A speeds from the raw pole records by a
different route (quadratic fit in q^2 of omega^2/q^2). Shared dependencies: exgc104 lattice (lat, gexact, tt_basis).
-> results/EX-GC106/EX-GC106_recompute.json. Our construction; not LaViolette's Model G and not Chain Theory."""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '4'
import itertools, json, sys, time
from pathlib import Path
import numpy as np
from scipy.linalg import expm
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc104 as X, exgc106 as Y
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC106'


def wentries(D):
    S = X.lat(D); out = []
    for a in range(S['n']):
        for b in range(S['n']):
            if S['deg'][a] != S['deg'][b]: continue
            Ia, Ib = set(S['orient'][a]), set(S['orient'][b])
            for s in S['cells'][a]:
                for s2 in S['cells'][b]:
                    w = 1.0
                    for i in range(D):
                        if i not in Ia and i not in Ib: w *= 1 / 3 if s[i] == s2[i] else 1 / 6
                        elif (i in Ia) != (i in Ib): w *= 0.5
                    out.append((a, s, b, s2, w))
    return out


def realspace(D, m, L, e, n, j, h=1e-3):
    S = X.lat(D); nn = S['n']; sites = list(itertools.product(range(L), repeat=D)); SI = {x: i for i, x in enumerate(sites)}
    idx = lambda x, a: SI[tuple(v % L for v in x)] * nn + a; dim = len(sites) * nn; dm = np.zeros((dim, dim)); E = wentries(D)
    for x in sites:
        for u, l, i, s in S['ups']:
            xp = list(x); xp[i] += 1; dm[idx(x, u), idx(xp, l)] += s; dm[idx(x, u), idx(x, l)] -= s
    q = np.zeros(D); q[:len(n)] = 2 * np.pi * j * np.array(n, float) / L

    def energy(eps):
        M = np.zeros((dim, dim))
        for y in sites:
            G = X.gexact(S, expm(eps * np.cos(q @ (np.array(y) + 0.5)) * np.asarray(e)))
            for a, s, b, s2, w in E:
                if G[a, b] != 0: M[idx(np.array(y) + s, a), idx(np.array(y) + s2, b)] += G[a, b] * w
        wv, V = np.linalg.eigh(M); Sg = (V * np.sqrt(wv)) @ V.T @ dm @ (V / np.sqrt(wv)) @ V.T
        if D == 3:
            ev = np.linalg.eigvalsh(Sg + Sg.T + m * np.kron(np.eye(len(sites)), S['Gam'])); return ev[ev < 0].sum()
        return -np.linalg.slogdet(Sg - Sg.T + m * np.eye(dim))[1]
    Ev = {k: energy(k * h) for k in (-2, -1, 0, 1, 2)}
    return (-Ev[2] + 16 * Ev[1] - 30 * Ev[0] + 16 * Ev[-1] - Ev[-2]) / (12 * h * h) / (L ** D / (2 if j else 1))


def main():
    t0 = time.time(); out = {}
    for D, L, dn, tk, j in ((4, 4, (1, 1, 1), 'x', 1), (4, 4, (1, 0, 0), 'p', 1), (3, 4, (1, 1, 0), 'x', 1)):
        e = X.tt_basis(dn, D)[tk]; rs = realspace(D, 0.5, L, e, dn, j); q = np.zeros(D); q[:3] = 2 * np.pi * j * np.array(dn, float) / L
        pe = Y.respE('W', 4, 0.5, L, q, [X.tolist(e)])['Pi'][0][0] if D == 4 else Y.respH('W', 0.5, L, q, X.tolist(e))['Pi']
        out[f'D{D}_L{L}_{"".join(map(str, dn))}_{tk}_j{j}'] = dict(realspace=rs, bloch=pe, rel=abs(rs / pe - 1)); print(out, time.time() - t0, flush=True)
    # Part A speeds by a separate route: omega^2/q^2 = c^2 + a q^2 + b q^4 (quadratic in q^2) at q -> 0
    alt = {}
    for p in sorted((OUT / 'records').glob('A_*.json')):
        r = json.loads(p.read_text()); qs = [k for k in r['res'] if k != '0']; q = np.array([float(k) for k in qs])
        w = np.array([r['res'][k]['pole']['omega'] or np.nan for k in qs])
        if np.isnan(w).any(): alt[p.stem] = None; continue
        alt[p.stem] = float(np.sqrt(np.polyfit(q ** 2, (w / q) ** 2, 2)[-1]))
    out['partA_c_alt'] = alt; out['wall_s'] = time.time() - t0
    (OUT / 'EX-GC106_recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
