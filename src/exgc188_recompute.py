"""EX-GC188 separate recompute.  Shares only numpy/scipy with src/exgc188.py (no Fock code, no state builder).
S1: closed-form single-particle values (contact amplitude 1/2, ring energy m - 2 cos(pi/4)), the bound-pair energy from a
first-quantized antisymmetric 2-particle ring Hamiltonian, and the uniform-fill R1 value from Wick's theorem.
S2: one sweep built in first quantization on the antisymmetric part of C^24 x C^24 (x 4 link states), spacing ratio and
2000-sweep link averages, for the registered pi twist and the post hoc 0.8 pi twist (disordered masses, same seed).
python src/exgc188_recompute.py -> results/EX-GC188/EX-GC188_recompute.json"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ[k] = '1'
import json
from pathlib import Path
import numpy as np
from scipy.linalg import expm

def ring1(m, twist, n=4):
    H = np.diag([m] * n).astype(complex)
    for s in range(n):
        t = (s + 1) % n; ph = 1 if s < n - 1 else np.exp(-1j * twist); H[t, s] -= ph; H[s, t] -= np.conj(ph)
    return H

def s1():
    E = lambda m: m - 2 * np.cos(np.pi / 4); mL, mH = 2.0, 4.0; out = {}
    # R1: one fermion with contact amplitude 1/2 in A: d0 amplitude (1/2)/sqrt2 -> Gamma = 1/8, any m
    out['R1_rest'] = 1 / 8
    # R1 uniform fill (product of four ring plane waves): Gamma = <d0^+ d1 d1^+ d0> = <n_d0>(1 - <n_d1>) + |<d1^+ d0>|^2 ...
    # Wick with one-body density rho (contacts: rho_xx = 1/4, off-element 0):  <d0^+ d0> = 1/4, <d1 d1^+> = 1 - 1/4
    out['R1_uniform'] = 0.25 * 0.75
    out['R1_phase'] = {f'{p:.4f}': (1 + np.cos(p)) / 8 for p in (0, np.pi / 2, np.pi)}
    out['R2_rest_light'], out['R2_rest_heavy'] = E(mL) ** 2, E(mH) ** 2
    out['R3_rest_light'], out['R3_rest_heavy'] = -0.4 * E(mL), -0.4 * E(mH)      # degree weight change A: 3/2.5 -> 2/2.5
    out['R4_uniform_light'] = (4 * E(mL)) ** 2; out['R4_vacuum_shift'] = (4 * 0.7) ** 2
    # bound pair: antisymmetric 2-particle states of ring A, interaction V n_s n_{s+1}
    h = ring1(mL, np.pi); n = 4; pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    H2 = np.zeros((6, 6), complex)
    for a, (i, j) in enumerate(pairs):
        for b, (k, l) in enumerate(pairs):
            H2[a, b] = h[i, k] * (j == l) + h[j, l] * (i == k) - h[i, l] * (j == k) - h[j, k] * (i == l)
        if (j - i) % n in (1, n - 1): H2[a, a] += -1.0
    Ep = float(np.linalg.eigvalsh(H2)[0]); out['E_pair'] = Ep; out['R2_bound'] = Ep ** 2
    return out

EDGES = [(0, 1), (1, 2), (3, 4), (4, 5), (0, 3), (1, 4), (2, 5)]
PLAQ = [(0, 1, 4, 3), (1, 2, 5, 4)]

def s2(rule, twist, m6, lam=np.pi / 4, sweeps=2000, avg_from=1000):
    M = 24; I = np.eye(M)
    def h1(lk, weighted):
        H = np.zeros((M, M), complex)
        deg = np.zeros(6)
        for x, y in EDGES: deg[x] += 1; deg[y] += 1
        diag = [(p[0], p[2]) if l == 0 else (p[1], p[3]) for p, l in zip(PLAQ, lk)]
        for x, y in diag: deg[x] += 1; deg[y] += 1
        w = deg / 2.5 if weighted else np.ones(6)
        return H, deg, diag, w
    L = [(a, b) for a in (0, 1) for b in (0, 1)]
    # antisymmetric 2-particle basis inside C^24 x C^24
    pairs = [(i, j) for i in range(M) for j in range(i + 1, M)]
    Pm = np.zeros((M * M, len(pairs)))
    for a, (i, j) in enumerate(pairs): Pm[i * M + j, a] = 1 / np.sqrt(2); Pm[j * M + i, a] = -1 / np.sqrt(2)
    two = lambda o: np.kron(o, I) + np.kron(I, o)          # one-body operator on two particles
    nP = len(pairs); D = 4 * nP; U = np.eye(D, dtype=complex)
    UR = np.zeros((D, D), complex); UT = np.zeros((D, D), complex)
    for b, lk in enumerate(L):
        _, deg, diag, w = h1(lk, rule == 'R3')
        HR = np.zeros((M, M), complex)
        for e in range(6): HR[4 * e:4 * e + 4, 4 * e:4 * e + 4] = w[e] * ring1(m6[e], twist)
        HT = np.zeros((M, M), complex)
        for x, y in EDGES + diag: HT[4 * x, 4 * y] -= 1; HT[4 * y, 4 * x] -= 1
        sl = slice(b * nP, (b + 1) * nP)
        UR[sl, sl] = Pm.T @ np.kron(expm(-0.5j * HR), expm(-0.5j * HR)) @ Pm
        UT[sl, sl] = Pm.T @ np.kron(expm(-0.5j * HT), expm(-0.5j * HT)) @ Pm
    UF = []
    for q, p in enumerate(PLAQ):
        a, b_, c, d = p; o = np.zeros((M, M))
        for y in (b_, d):
            for x in (a, c): o[4 * y, 4 * x] += 0.5          # d1^+ d0 as a one-body matrix
        blk = Pm.T @ two(o) @ Pm if rule == 'R1' else np.eye(nP)
        G = np.zeros((D, D), complex)
        for i, lk in enumerate(L):
            if lk[q]: continue
            j = L.index(tuple(1 if r == q else lk[r] for r in range(2)))
            G[j * nP:(j + 1) * nP, i * nP:(i + 1) * nP] += blk; G[i * nP:(i + 1) * nP, j * nP:(j + 1) * nP] += blk.conj().T
        UF.append(expm(-1j * lam * G))
    U = UF[1] @ UF[0] @ UT @ UR
    ev = np.linalg.eigvals(U); th = np.sort(np.angle(ev)); s = np.diff(np.concatenate([th, [th[0] + 2 * np.pi]]))
    with np.errstate(invalid='ignore'): r = np.minimum(s[:-1], s[1:]) / np.maximum(s[:-1], s[1:])
    k = twist / 4; pw = np.exp(1j * k * np.arange(4)) / 2
    o0 = np.zeros(M, complex); o5 = np.zeros(M, complex); o0[0:4] = pw; o5[20:24] = pw
    psi2 = (np.kron(o0, o5) - np.kron(o5, o0)) / np.sqrt(2); v = np.zeros(D, complex); v[:nP] = Pm.T @ psi2
    z1 = z2 = pur = 0.0; cnt = 0
    for t in range(1, sweeps + 1):
        v = U @ v
        if t > avg_from:
            Mx = v.reshape(4, nP); rho = Mx @ Mx.conj().T; pl = np.real(np.diag(rho))
            z1 += sum(pl[i] * (1 - 2 * L[i][0]) for i in range(4)); z2 += sum(pl[i] * (1 - 2 * L[i][1]) for i in range(4))
            pur += float(np.real(np.trace(rho @ rho))); cnt += 1
    return dict(r=float(np.nanmean(r)), Z1=z1 / cnt, Z2=z2 / cnt, purity=pur / cnt)

if __name__ == '__main__':
    rng = np.random.default_rng(20261225); m6 = list(2.0 * (1 + 0.05 * rng.uniform(-1, 1, 6)))
    out = dict(S1=s1(), S2={})
    for rule in ('R1', 'R3'):
        for tw, lab in ((np.pi, 'pi'), (0.8 * np.pi, '0.8pi')):
            out['S2'][f'{rule}_N2_dis_{lab}'] = s2(rule, tw, m6); print(rule, lab, out['S2'][f'{rule}_N2_dis_{lab}'], flush=True)
    p = Path('results/EX-GC188'); (p / 'EX-GC188_recompute.json').write_text(json.dumps(out, indent=1))
