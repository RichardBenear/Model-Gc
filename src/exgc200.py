"""EX-GC200 (exploratory): layers of cells added along x and y in 3+1; the squares c1 and the cross term A of the vacuum phase.
CVM, our construction.  Forecasts: explore/LOG.md row.  Cell = 2x2x2 sites, H = X_x + Z X_y + Z Z X_z + m Z Z Z, E^2 = m^2 + 4 sum sin^2(P/2).
python src/exgc200.py"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ[k] = '1'
import json, time
from functools import lru_cache
from multiprocessing import Pool
from pathlib import Path
import numpy as np
from exgc199 import isometry, ham, amplitudes
OUT = Path('results/EX-GC200'); NEW, NZ, UNIT = 27, 12, 1 / (6 * np.pi); Z = np.diag([1., -1.]).astype(complex); I2 = np.eye(2)
def kr(*a):
    r = np.eye(1)
    for x in a: r = np.kron(r, x)
    return r
def X(P): f = -2j * np.sin(P / 2); return np.array([[0, f], [np.conj(f), 0]])
def bloch(P, m): return kr(X(P[0]), I2, I2) + kr(Z, X(P[1]), I2) + kr(Z, Z, X(P[2])) + m * kr(Z, Z, Z)
def grid(n): return 2 * np.pi * (np.arange(n) - n // 2) / n
def layer(axis, n, P, m):
    """H of a ring of n cells along `axis`, momenta P of the other two axes; index order (ring site, other axes' 4 states)"""
    s = np.kron(np.eye(n), Z); hop = ham(n, 0.); o = [i for i in range(3) if i != axis]
    # internal factors in the order (axis, others); other axes' operators carry Z on every lower-numbered axis
    def term(i): fac = {j: (Z if j < i else I2) for j in range(3)}; return fac
    H = 0
    for i in range(3):
        fac = term(i); fac[i] = hop if i == axis else X(P[i])
        if i != axis: fac[axis] = s if axis < i else np.eye(2 * n)
        H = H + np.kron(fac[axis], np.kron(fac[o[0]], fac[o[1]]))
    return H + m * np.kron(s, np.kron(Z, Z))
def perm(axis):
    """matrix taking (axis, others) order of the 8 internal states to (x, y, z) order"""
    o = [axis] + [i for i in range(3) if i != axis]; M = np.zeros((8, 8))
    for a in range(8): b = [(a >> 2) & 1, (a >> 1) & 1, a & 1]; c = [0] * 3; [c.__setitem__(o[i], b[i]) for i in range(3)]; M[c[0] * 4 + c[1] * 2 + c[2], a] = 1
    return M
@lru_cache(None)
def iso(n, w): V = isometry(n, w, (n + 1) // 2); return V, np.linalg.svd(V)[0][:, 2 * n:]
def blocks(O, axis, n, P, m, J):
    """pair operators at zero total momentum, u_emp X u_occ^+, for every ring momentum; O = occupied orbitals of the ring state"""
    G = grid(n); x = (np.arange(2 * n) - .5) / 2; Q = perm(axis); We, Wo = [], []; UE, UO = [], []
    for g in G:
        q = list(P); q[axis] = g; e, u = np.linalg.eigh(bloch(q, m)); ph = np.exp(1j * g * x) / np.sqrt(n); loc = Q.T @ u                    # back to (axis, others) order
        full = np.einsum('s,sab->sab', ph, np.stack([loc.reshape(2, 4, 8)[a % 2] for a in range(2 * n)])).reshape(8 * n, 8); Wo.append(full[:, :4]); We.append(full[:, 4:]); UO.append(u[:, :4]); UE.append(u[:, 4:])
    M = np.hstack(Wo).conj().T @ O; R = np.hstack(We).conj().T @ O; Xm = R @ np.linalg.inv(M); return np.array([UE[i] @ Xm[4 * i:4 * i + 4, 4 * i:4 * i + 4] @ UO[i].conj().T for i in range(n)]) * n
def pair_ops(axis, P, m, w):
    n = NEW - 1; H0, H1 = layer(axis, n, P, m), layer(axis, NEW, P, m); V, C = iso(n, w); V4, C4 = np.kron(V, np.eye(4)), np.kron(C, np.eye(4)); occ = np.linalg.eigh(H0)[1][:, :4 * n]; g = C4 @ np.linalg.eigh(C4.T @ H1 @ C4)[1][:, :4]
    add = blocks(np.c_[V4 @ occ, g], axis, NEW, P, m, 0); U = np.linalg.eigh(H1)[1][:, :4 * NEW]; null = np.linalg.svd(g.conj().T @ U)[2][4:].conj().T; r = blocks(V4.T @ (U @ null), axis, n, P, m, 0)
    Go, Gn = grid(n), grid(NEW); rem = np.array([[np.interp(Gn, Go, r[:, i, j].real) + 1j * np.interp(Gn, Go, r[:, i, j].imag) for j in range(8)] for i in range(8)]).transpose(2, 0, 1); return add, rem
def task(a):
    axis, w, m, ip, iz = a; G = grid(NEW)[NEW // 2:]; pz = np.pi * (iz + .5) / NZ; P = [None, G[ip], pz] if axis == 0 else [G[ip], None, pz]; A, R = pair_ops(axis, P, m, w); h = NEW // 2; return a, A[h:], R[h:]
def scalar(m, n=48):
    g = 2 * np.pi * (np.arange(n) + .5) / n; s = 4 * np.sin(g / 2) ** 2; x, y, z = np.meshgrid(s, s, s, indexing='ij'); E2 = m * m + x + y + z; f = lambda u: 1 - u / E2; w = 1 / (16 * np.sqrt(E2)); return float((w * f(x) ** 2).mean()), float((w * f(x) * f(y)).mean())
def continuum(m, L=40., n=400000):
    """fermion, check of the paper formulas by angular averages: massless limit gives A/c1 = -1/2"""
    p = (np.arange(n) + .5) * L / n; E = np.hypot(p, m); c1 = (p ** 2 * (p ** 2 * (E ** 2 / 3 - p ** 2 / 5)) / (4 * E ** 5)).sum(); A = -(p ** 2 * p ** 4 / 15 / (4 * E ** 5)).sum(); return float(A / c1)
def main():
    t = time.time(); h = NEW // 2 + 1; WS, MS = (2, 4, 8), (.1, .3, 1.); jobs = [(ax, w, m, ip, iz) for w in WS for m in MS for ax in (0, 1) for ip in range(h) for iz in range(NZ)]
    with Pool(4) as p: res = p.map(task, jobs, chunksize=4)
    D = {r[0]: r[1:] for r in res}; G = grid(NEW)[NEW // 2:]; wt = np.where(np.arange(h) == 0, 1., 2.); V = dict(cases={}); raw = {}
    for w in WS:
        one = {}
        for m in MS:
            c = dict(add_add=[0., 0., 0.], add_remove=[0., 0., 0.])
            for iz in range(NZ):
                pz = np.pi * (iz + .5) / NZ; Ax, Rx = [np.stack([D[(0, w, m, j, iz)][q] for j in range(h)], 1) for q in (0, 1)]; Ay, Ry = [np.stack([D[(1, w, m, i, iz)][q] for i in range(h)], 0) for q in (0, 1)]        # [ix, iy]
                E = np.sqrt(m * m + 4 * (np.sin(G / 2)[:, None] ** 2 + np.sin(G / 2)[None] ** 2 + np.sin(pz / 2) ** 2)); W = wt[:, None] * wt[None] / (2 * E) / NEW ** 2 / NZ; ip = lambda a, b: float((W * np.einsum('xyab,xyab->xy', a.conj(), b).real).sum())
                for q, (a, b) in enumerate(((Ax, Ax), (Ay, Ay))): c['add_remove'][q] += ip(a, b)
                c['add_remove'][2] += ip(Ax, Ay); c['add_add'][0] -= ip(Rx, Ax); c['add_add'][1] -= ip(Ry, Ay); c['add_add'][2] -= (ip(Rx, Ay) + ip(Ry, Ax)) / 2
            r = {k: dict(c1=v[0] / UNIT, c1_y=v[1] / UNIT, A=v[2] / UNIT, ratio=v[2] / v[0], number_only=(v[0] - v[2]) / UNIT, same_direction=-v[2] / UNIT, uniform=(v[0] + 2 * v[2]) / UNIT) for k, v in c.items()}; V['cases'][f'w{w}_m{m}'] = r
    # Q1: four 1+1 fields of mass mu(p_y, p_z)
    chk = {}
    for m in (.1, .3):
        tot = 0
        for iy in range(h):
            for iz in range(NZ): mu = np.sqrt(m * m + 4 * np.sin(G[iy] / 2) ** 2 + 4 * np.sin(np.pi * (iz + .5) / NZ / 2) ** 2); a = amplitudes(NEW - 1, mu, 4); tot += wt[iy] * float((np.abs(np.diag(a['A'])) ** 2 / (2 * a['E'])).sum()) / NEW ** 2 / NZ
        chk[f'm{m}'] = 4 * tot / UNIT / V['cases'][f'w4_m{m}']['add_remove']['c1']
    V['chain_check_ratio'] = chk; V['scalar'] = {f'm{m}': dict(zip(('c1', 'A', 'number_only', 'uniform'), (lambda s: (s[0] / UNIT, s[1] / UNIT, (s[0] - s[1]) / UNIT, (s[0] + 2 * s[1]) / UNIT))(scalar(m)))) for m in MS}; V['continuum_ratio_massless_limit'] = continuum(1e-3)
    g = lambda w, m, k: V['cases'][f'w{w}_m{m}']['add_add'][k]; cs = [(w, m) for w in WS for m in MS]
    V['Q1'] = bool(all(abs(x - 1) < .02 for x in chk.values()) and all(.6 <= g(4, m, 'c1') <= 1 for m in (.1, .3))); V['Q2'] = bool(all(g(*c, 'A') < 0 for c in cs)); V['Q3'] = bool(all(-.5 <= g(w, .1, 'ratio') <= -.25 and g(w, 1., 'ratio') > g(w, .1, 'ratio') for w in WS))
    V['Q4'] = bool(all(g(*c, 'number_only') > 0 for c in cs) and all(s['number_only'] > 0 and s['A'] > 0 for s in V['scalar'].values())); V['Q5'] = bool(all(abs(g(w, .3, k) / g(w, .1, k) - 1) < .1 for w in WS for k in ('c1', 'A'))); V['Q6'] = bool(all(g(*c, 'uniform') >= 0 for c in cs)); V['core_h'] = 4 * (time.time() - t) / 3600
    (OUT / 'EX-GC200_score.json').write_text(json.dumps(V, indent=1))
    for k, v in V['cases'].items(): print(k, {a: {b: round(x, 3) for b, x in c.items()} for a, c in v.items()})
    print({k: v for k, v in V.items() if k != 'cases'})
if __name__ == '__main__': main()
