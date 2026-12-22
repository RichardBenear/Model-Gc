"""EX-GC171 Stage A: a true (Wilson-Dirac) spinor riding its cell's winding-w shape cycle; the ring is the cycle.
Plan: spec/EX-GC171_plan.md, "Stage A frozen pre-run specification". Our construction. No Pauli-Villars fields.
  python src/exgc171.py      -> results/EX-GC171/exgc171_A.json
"""
import os
for k in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[k] = '1'
import json, time, platform
from pathlib import Path
import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
D = ROOT / 'results/EX-GC171'; D.mkdir(parents=True, exist_ok=True)
T = 0.5
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1, -1]).astype(complex)
I2 = np.eye(2)
G = [np.kron(s1, sk) for sk in (s1, s2, s3)] + [np.kron(s2, I2)]
G5 = G[0] @ G[1] @ G[2] @ G[3]
PR, PL = (np.eye(4) + G5) / 2, (np.eye(4) - G5) / 2
G12 = G[0] @ G[1]


def Ulink(w, n):
    return expm(-(w * np.pi / (2 * n)) * G12)


def ring_term(w, n, t=T, scale=1.0):
    U = Ulink(w, n); Ui = np.linalg.inv(U)
    M = np.zeros((4 * n, 4 * n), complex)
    for j in range(n):
        a, b, c = slice(4 * j, 4 * j + 4), slice(4 * ((j + 1) % n), 4 * ((j + 1) % n) + 4), slice(4 * ((j - 1) % n), 4 * ((j - 1) % n) + 4)
        M[a, a] += t * np.eye(4)
        M[a, b] += -t * PR @ U
        M[a, c] += -t * PL @ Ui
    return scale * M


def site_gammas(w, n, reading):
    out = []
    for j in range(n):
        S = expm(-(w * np.pi * j / (2 * n)) * G12) if reading == 'ii' else np.eye(4)
        Si = np.linalg.inv(S)
        out.append([S @ g @ Si for g in G])
    return out


def D4_blocks(P, gam_j, r, tw=1.0):
    """P: (K, 4) complex/real momenta -> (K, 4n, 4n) block-diagonal 4D part. tw multiplies the time (mu=3) hop."""
    n = len(gam_j); K = len(P)
    out = np.zeros((K, 4 * n, 4 * n), complex)
    sn, W = np.sin(P), r * (1 - np.cos(P))
    for j, gs in enumerate(gam_j):
        blk = sum(1j * sn[:, m, None, None] * gs[m][None] for m in range(4)) + W.sum(1)[:, None, None] * np.eye(4)[None]
        out[:, 4 * j:4 * j + 4, 4 * j:4 * j + 4] = blk
    return out


def Dmat(P, w, n, reading, r, ring_scale=1.0):
    return D4_blocks(np.atleast_2d(P), site_gammas(w, n, reading), r) + ring_term(w, n, scale=ring_scale)[None]


def mu_modes(n, theta, t=T):
    k = (2 * np.pi * np.arange(n) + theta) / n
    return t * (1 - np.exp(1j * k))


def sigma_closed(p, n, r, theta=np.pi):
    s2 = np.sum(np.sin(p) ** 2); W = r * np.sum(1 - np.cos(p))
    mu = mu_modes(n, theta)
    return float(np.min(np.sqrt(s2 + (W + mu.real) ** 2 + mu.imag ** 2)))


def smin(M):
    return float(np.linalg.svd(M, compute_uv=False)[-1])


def grid4(L):
    x = 2 * np.pi * (np.arange(L) + 0.5) / L - np.pi
    return np.stack(np.meshgrid(x, x, x, x, indexing='ij'), -1).reshape(-1, 4)


def V(w, n, reading, r, L, chunk=4096):
    P = grid4(L); tot = 0.0
    gam = site_gammas(w, n, reading); R = ring_term(w, n)
    for i in range(0, len(P), chunk):
        M = D4_blocks(P[i:i + chunk], gam, r) + R[None]
        tot += float(np.sum(np.linalg.slogdet(M)[1]))
    return -tot / len(P) / n


def pole_closed(n, N, r, ring_pow=1):
    mu = mu_modes(n, np.pi) * N ** ring_pow
    roots = []
    for m in mu:
        f = lambda E: -np.sinh(E) ** 2 + (m.real - r * (np.cosh(E) - 1)) ** 2 + m.imag ** 2
        roots.append(brentq(f, 1e-12, 3.0))
    return min(roots)


def main():
    t0 = time.process_time()
    out = dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__, t=T)
    rng = np.random.default_rng(171)
    # G1
    P = rng.uniform(-np.pi, np.pi, size=(20, 4)); g1 = 0.0
    for p in P:
        for r in (1, -1):
            M = D4_blocks(p[None], site_gammas(0, 3, 'i'), r)[0]
            sv = np.linalg.svd(M, compute_uv=False)
            ex = np.sqrt(np.sum(np.sin(p) ** 2) + (r * np.sum(1 - np.cos(p))) ** 2)
            g1 = max(g1, float(np.abs(sv - ex).max()))
    out['G1'] = g1
    # A1
    A1 = {}
    target = {0: np.eye(4), 1: -G12, 2: -np.eye(4), 3: G12}
    for n in range(3, 25):
        for w in range(4):
            A1[f'{w}_{n}'] = float(np.abs(np.linalg.matrix_power(Ulink(w, n), n) - target[w]).max())
    out['A1_maxdev'] = max(A1.values())
    # A2
    A2 = []
    for n in range(3, 25):
        for reading in ('i', 'ii'):
            for r in (1, -1):
                m = smin(Dmat(np.zeros(4), 2, n, reading, r)[0])
                A2.append(dict(n=n, reading=reading, r=r, smin=m, exact=2 * T * np.sin(np.pi / (2 * n))))
    out['A2'] = A2
    # A3
    dirs = {'in_plane': [1, 0, 0, 0], 'out_plane': [0, 0, 1, 0], 'diag12': [2 ** -.5, 2 ** -.5, 0, 0], 'time': [0, 0, 0, 1]}
    A3 = []
    for n in (4, 8, 12, 16, 24):
        for reading in ('i', 'ii'):
            s0 = smin(Dmat(np.zeros(4), 2, n, reading, 1)[0])
            row = dict(n=n, reading=reading, sigma0=s0, c2={}, closed_dev=0.0)
            for name, d in dirs.items():
                sig = {}
                for s in (0.01, 0.02, 0.04, 0.08):
                    p = s * np.array(d)
                    sig[s] = smin(Dmat(p, 2, n, reading, 1)[0])
                    if reading == 'ii':
                        row['closed_dev'] = max(row['closed_dev'], abs(sig[s] - sigma_closed(p, n, 1)))
                c1 = (sig[0.01] ** 2 - s0 ** 2) / 0.01 ** 2; c2 = (sig[0.02] ** 2 - s0 ** 2) / 0.02 ** 2
                row['c2'][name] = dict(richardson=(4 * c1 - c2) / 3, s=[sig[s] for s in sorted(sig)])
            ci, co = row['c2']['in_plane']['richardson'], row['c2']['out_plane']['richardson']
            row['aniso_in_out'] = abs(ci - co) / co
            mu0 = mu_modes(n, np.pi)[np.argmin(np.abs(mu_modes(n, np.pi)))]
            row['baseline_c2'] = 1 + mu0.real
            A3.append(row)
            print('A3', n, reading, round(row['aniso_in_out'], 6), {k: round(v['richardson'], 5) for k, v in row['c2'].items()}, flush=True)
    out['A3'] = A3
    # A5
    A5 = []
    for n in (12, 24):
        for pw in (1, 2):
            Ep, Em, E1 = pole_closed(n, 1.01, 1, pw), pole_closed(n, 0.99, 1, pw), pole_closed(n, 1.0, 1, pw)
            Wt = (np.log(Ep) - np.log(Em)) / (np.log(1.01) - np.log(0.99))
            # matrix-path check of the pole (N = 1): smallest singular value of D at p = (0,0,0,iE)
            Mpole = Dmat(np.array([0, 0, 0, 1j * E1]), 2, n, 'ii', 1)[0]
            A5.append(dict(n=n, ring_weight_power=pw, E=E1, W=Wt, matrix_smin_at_pole=smin(Mpole)))
    out['A5'] = A5
    print('A5', A5, flush=True)
    # A4
    A4 = []
    for n in (4, 8, 12):
        for reading in ('i', 'ii'):
            for r in (1, -1):
                vals = {w: V(w, n, reading, r, 12) for w in range(4)}
                A4.append(dict(n=n, reading=reading, r=r, L=12, V=vals))
                print('A4', n, reading, r, {w: v - vals[0] for w, v in vals.items()}, round(time.process_time() - t0), flush=True)
    G2 = {}
    for reading in ('i', 'ii'):
        v16 = {w: V(w, 8, reading, 1, 16) for w in range(4)}
        v12 = next(a['V'] for a in A4 if a['n'] == 8 and a['reading'] == reading and a['r'] == 1)
        G2[reading] = dict(V16=v16, rel={w: abs((v16[w] - v16[0]) / (v12[w] - v12[0]) - 1) for w in (1, 2, 3)})
        print('G2', reading, G2[reading]['rel'], flush=True)
    out['A4'] = A4; out['G2'] = G2
    out['cpu_s'] = time.process_time() - t0
    (D / 'exgc171_A.json').write_text(json.dumps(out, indent=1, default=float))
    print('cpu_s', out['cpu_s'])


if __name__ == '__main__':
    main()
