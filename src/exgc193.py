"""EX-GC193 (exploratory): does the split-step-walk vacuum of EX-GC192 decay through a weak on-site interaction?
CVM, our construction.  Forecasts: explore/LOG.md row.
One tick = exp(-i g sum_x q_x^2/2) * (walk).  q = charge (D) or psi-bar psi (S).
python src/exgc193.py rate | box -> results/EX-GC193/EX-GC193_{rate,box}.json"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ[k] = '1'
import json, sys, time, itertools
from pathlib import Path
from multiprocessing import Pool
import numpy as np
from exgc192 import AL, BE, walk
OUT = Path('results/EX-GC193'); VERT = {'D': np.eye(4), 'S': BE}; HOPS = (.40, .60, .65, .70, .75, .80); MS = (.05, .2, .5)
GA = np.array([*AL, BE])

def nvec(k, m, tau):
    """omega, n with U = cos w - i sin w n.Gamma; k (N,3)"""
    U = walk(2 * np.sin(k / 2), m, tau, np.zeros(3), 0.); c = np.einsum('kii->k', U).real / 4
    v = np.einsum('jab,kba->kj', GA, U).imag * -1 / 4; s = np.linalg.norm(v, axis=1); return np.arctan2(s, c), v / s[:, None]
def M2(n, V):
    """spin-summed |antisymmetrised matrix element|^2 for particles 1, 2 (momenta p1, p2) and holes 3, 4"""
    P = [(np.eye(4) + sg * np.einsum('kj,jab->kab', q, GA)) / 2 for q, sg in zip(n, (1, 1, -1, -1))]
    A = lambda p, h: P[p] @ V @ P[h] @ V; t = lambda X: np.einsum('kii->k', X).real
    return t(A(0, 2)) * t(A(1, 3)) + t(A(0, 3)) * t(A(1, 2)) - 2 * np.einsum('kab,kba->k', A(0, 2), P[1] @ V @ P[3] @ V).real

def rate(a):
    hop, m, N = a; tau = hop * np.pi / 2; rng = np.random.default_rng([193, int(hop * 100), int(m * 100)]); eta = .02 * np.pi; tot = {q: [] for q in VERT}; wmax = 0.
    for _ in range(N // 50000):
        k = rng.uniform(-np.pi, np.pi, (3, 50000, 3)); k4 = (k[0] + k[1] - k[2] + np.pi) % (2 * np.pi) - np.pi; w, n = zip(*[nvec(q, m, tau) for q in (*k, k4)])
        O = sum(w) - 2 * np.pi; wmax = max(wmax, max(q.max() for q in w)); near = np.abs(O) < eta; d = near / (2 * eta)     # box-shaped delta
        for q, V in VERT.items():
            f = np.zeros(50000); f[near] = M2([x[near] for x in n], V) if near.any() else 0; tot[q].append(2 * np.pi * .25 * (f * d).mean())
    return dict(hop=hop, m=m, omega_max_over_pi=float(wmax / np.pi), **{q: [float(np.mean(v)), float(np.std(v) / np.sqrt(len(v)))] for q, v in tot.items()})

# ---------- exact box, 2 x 2 x 1 sites, 16 modes, 8 fermions
SITES = np.array([(x, y, 0) for x in range(2) for y in range(2)]); NM = 16
ST = np.array([sum(1 << i for i in c) for c in itertools.combinations(range(NM), 8)]); ST.sort(); BIT = (ST[:, None] >> np.arange(NM)) & 1
PAIR = []
for j in range(NM - 1):
    i = np.where((BIT[:, j] == 1) & (BIT[:, j + 1] == 0))[0]; PAIR.append((i, np.searchsorted(ST, ST[i] ^ (3 << j))))
def givens(W):
    """W unitary -> list of adjacent rotations and phases with W = G1 G2 ... D (applied right to left)"""
    A = W.astype(complex).copy(); ops = []
    for c in range(NM):
        for r in range(NM - 1, c, -1):
            a, b = A[r - 1, c], A[r, c]; h = np.hypot(abs(a), abs(b))
            if abs(b) < 1e-15: continue
            g = np.array([[a.conj(), b.conj()], [-b, a]]) / h; A[r - 1:r + 1] = g @ A[r - 1:r + 1]; ops.append((r - 1, g.conj().T))
    return ops, np.diag(A).copy()
def apply(gd, psi):
    """second-quantised W: a+_j -> sum_i W_ij a+_i"""
    ops, D = gd; psi = psi * np.exp(1j * (BIT @ np.angle(D)))
    for j, g in reversed(ops):
        i1, i2 = PAIR[j]; x, y = psi[i1], psi[i2]; psi[i1], psi[i2] = g[0, 0] * x + g[0, 1] * y, g[1, 0] * x + g[1, 1] * y
        both = (BIT[:, j] & BIT[:, j + 1]).astype(bool); psi[both] *= np.linalg.det(g)
    return psi
def onebody(hop, m, tw):
    """walk eigenmodes in the box: columns, phases w (particles +, holes -), k index"""
    tau = hop * np.pi / 2; cols, w = [], []
    for nx in range(2):
        for ny in range(2):
            k = np.array([[np.pi * nx + tw[0], np.pi * ny + tw[1], tw[2]]]); k = (k + np.pi) % (2 * np.pi) - np.pi
            om, n = nvec(k, m, tau); e, v = np.linalg.eigh(np.einsum('j,jab->ab', n[0], GA)); pl = np.exp(1j * SITES @ k[0]) / 2
            for a in range(4): cols.append(np.kron(pl, v[:, a])); w.append(om[0] * np.sign(e[a]))
    return np.array(cols).T, np.array(w)
OCC = BIT.reshape(-1, 4, 4); Q2 = {'D': ((OCC.sum(2) - 2.) ** 2).sum(1) / 2, 'S': ((OCC @ np.array([1, 1, -1, -1.])) ** 2).sum(1) / 2}
def box(a):
    hop, m, tw, q, g, T = a; W, w = onebody(hop, m, tw); U = W @ np.diag(np.exp(-1j * w)) @ W.conj().T; gU, gW, gB = givens(U), givens(W), givens(W.conj().T)
    e0 = np.zeros(len(ST), complex); e0[np.where((BIT == (w < 0)).all(1))[0][0]] = 1; psi = apply(gW, e0.copy()); v0 = psi.copy(); ph = np.exp(-1j * g * Q2[q]); out = []
    if T <= 60:                                     # perturbative comparison: first-order state amplitudes outside the vacuum
        X = apply(gB, Q2[q] * v0); Om = BIT @ w - w[w < 0].sum(); geo = np.where(np.abs(np.sin(Om / 2)) > 1e-12, np.sin(T * Om / 2) / np.where(np.sin(Om / 2) == 0, 1, np.sin(Om / 2)), T)
        keep = np.abs(e0) == 0; pt = float((g * g * np.abs(X) ** 2 * geo ** 2)[keep].sum())
    for t in range(T):
        psi = apply(gU, psi) * ph
        if T > 60 and t >= T // 2 and t % 10 == 0: p = np.abs(apply(gB, psi.copy())) ** 2; out.append(float(p @ (BIT @ (w > 0))) / 4)
    r = dict(hop=hop, m=m, twist=list(tw), q=q, g=g, T=T, norm=float(np.vdot(psi, psi).real))
    if T <= 60: r.update(lost=float(r['norm'] - abs(np.vdot(v0, psi)) ** 2), pt=pt)
    else: r['excited_per_cell'] = float(np.mean(out))
    return r
def main(what):
    t0 = time.time(); OUT.mkdir(parents=True, exist_ok=True)
    with Pool(4) as p:
        if what == 'rate': rows = p.map(rate, [(h, m, 1000000) for h in HOPS for m in MS], chunksize=1)
        else:
            tw = np.random.default_rng(193).uniform(0, np.pi, (4, 3)).tolist()
            jobs = [(h, .2, t, q, .3, 200) for h in (.40, .60, .70, .80) for t in tw for q in 'DS'] + [(h, .2, t, q, .01, 60) for h in (.40, .70) for t in tw[:2] for q in 'DS']; rows = p.map(box, jobs, chunksize=1)
    (OUT / f'EX-GC193_{what}.json').write_text(json.dumps(dict(rows=rows, wall_s=round(time.time() - t0, 1)), indent=1))
    for r in rows: print(r)
    print('wall', time.time() - t0)
if __name__ == '__main__': main(sys.argv[1])
