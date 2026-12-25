"""EX-GC193 separate recompute (imports nothing from src/exgc193.py or exgc192.py).
(a) decay rate from explicit 4-spinors (eigenvectors of the 4x4 walk), antisymmetrised amplitudes summed one by one, a
    Gaussian delta of a different width, other random momenta.  (b) box: walk generator h = i log U on 16 modes as a sparse
    many-body matrix with explicit Jordan-Wigner signs, evolved by expm_multiply."""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS'): os.environ[k] = '1'
import json, time, itertools
from pathlib import Path
from multiprocessing import Pool
import numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import expm_multiply
OUT = Path('results/EX-GC193'); s1 = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1. + 0j, -1])]
G = [np.kron(s1[0], p) for p in s1] + [np.kron(s1[2], np.eye(2))]; VT = {'D': np.eye(4), 'S': G[3].real}
def U1(k, m, tau):
    k = np.atleast_2d(k); q = 2 * np.sin(k / 2) * tau; e = lambda j, t: np.cos(t)[:, None, None] * np.eye(4) - 1j * np.sin(t)[:, None, None] * G[j]; mm = np.full(len(k), m * tau / 2)
    u = e(3, mm)
    for j, t in ((0, q[:, 0] / 2), (1, q[:, 1] / 2), (2, q[:, 2]), (1, q[:, 1] / 2), (0, q[:, 0] / 2), (3, mm)): u = u @ e(j, t)
    return u
def spin(k, m, tau):
    u = U1(k, m, tau); H = 1j * (u - u.conj().transpose(0, 2, 1)) / 2; e, v = np.linalg.eigh(H); c = np.einsum('kii->k', u).real / 4
    return np.arctan2(e[:, 3], c), v[:, :, 2:], v[:, :, :2]                  # omega, particle spinors, hole spinors
def rate(a):
    hop, m = a; tau = hop * np.pi / 2; rng = np.random.default_rng([7, int(1000 * hop), int(1000 * m)]); sg = .015 * np.pi; N = 40000; acc = {'D': [], 'S': []}
    for _ in range(8):
        K = [rng.random((N, 3)) * 2 * np.pi - np.pi for _ in range(3)]; K.append((K[0] + K[1] - K[2] + np.pi) % (2 * np.pi) - np.pi)
        W = [spin(k, m, tau) for k in K]; d = np.exp(-(sum(w[0] for w in W) - 2 * np.pi) ** 2 / (2 * sg * sg)) / np.sqrt(2 * np.pi) / sg
        for q, V in VT.items():
            o = lambda p, h: np.einsum('kai,ab,kbj->kij', W[p][1].conj(), V, W[h][2]); M = np.einsum('kac,kbd->kabcd', o(0, 2), o(1, 3)) - np.einsum('kad,kbc->kabcd', o(0, 3), o(1, 2))
            acc[q].append(2 * np.pi / 4 * float(((np.abs(M) ** 2).sum((1, 2, 3, 4)) * d).mean()))
    return dict(hop=hop, m=m, **{q: [float(np.mean(v)), float(np.std(v) / np.sqrt(8))] for q, v in acc.items()})
ST = sorted(sum(1 << i for i in c) for c in itertools.combinations(range(16), 8)); IX = {s: i for i, s in enumerate(ST)}; NB = np.array([[s >> i & 1 for i in range(16)] for s in ST])
def lift(h):
    r, c, v = [], [], []
    for j, s in enumerate(ST):
        for b in range(16):
            if not s >> b & 1: continue
            t = s ^ (1 << b); sb = bin(t & ((1 << b) - 1)).count('1')
            for a in range(16):
                if t >> a & 1 or abs(h[a, b]) < 1e-14: continue
                r.append(IX[t | 1 << a]); c.append(j); v.append(h[a, b] * (-1) ** (sb + bin(t & ((1 << a) - 1)).count('1')))
    return sp.csr_matrix((v, (r, c)), shape=(len(ST),) * 2)
def box(R):
    tw = np.array(R['twist']); tau = R['hop'] * np.pi / 2; X = np.array([(x, y, 0) for x in range(2) for y in range(2)]); h = np.zeros((16, 16), complex); Pp = h.copy()
    for a, b in itertools.product(range(2), range(2)):
        k = np.array([np.pi * a, np.pi * b, 0]) + tw; k = (k + np.pi) % (2 * np.pi) - np.pi; w, p, q = spin(k, R['m'], tau); f = np.exp(1j * X @ k) / 2
        A, B = p[0] @ p[0].conj().T, q[0] @ q[0].conj().T; h += np.kron(np.outer(f, f.conj()), w[0] * (A - B)); Pp += np.kron(np.outer(f, f.conj()), A)
    H = lift(h); NP = lift(Pp); o = NB.reshape(-1, 4, 4); q = (o.sum(2) - 2.) if R['q'] == 'D' else o[..., 0] + o[..., 1] - o[..., 2] - 1. * o[..., 3]; ph = np.exp(-.5j * R['g'] * (q ** 2).sum(1))
    e, v = np.linalg.eigh(h); occ = v[:, :8]; psi = np.array([np.linalg.det(occ[np.where(n)[0]]) for n in NB]); v0 = psi.copy(); late = []   # Slater determinant
    for t in range(R['T']):
        psi = expm_multiply(-1j * H, psi) * ph
        if R['T'] > 60 and t >= R['T'] // 2 and t % 10 == 0: late.append(np.vdot(psi, NP @ psi).real / 4)
    new = float(np.mean(late)) if late else float(np.vdot(psi, psi).real - abs(np.vdot(v0, psi)) ** 2); old = R.get('excited_per_cell', R.get('lost')); return dict(hop=R['hop'], q=R['q'], g=R['g'], T=R['T'], main=old, recompute=new)
if __name__ == '__main__':
    t0 = time.time(); M = json.loads((OUT / 'EX-GC193_rate.json').read_text())['rows']; bx = json.loads((OUT / 'EX-GC193_box.json').read_text())['rows']
    pick = [bx[0], bx[17], bx[19]] + bx[-6:-3]
    with Pool(4) as p: a = p.map_async(rate, [(r['hop'], r['m']) for r in M if r['m'] == .2 or r['hop'] in (.4, .8)], chunksize=1); b = p.map(box, pick, chunksize=1); a = a.get()
    for r in a: o = [x for x in M if (x['hop'], x['m']) == (r['hop'], r['m'])][0]; r['main'] = dict(D=o['D'], S=o['S']); print(r['hop'], r['m'], {q: (np.round(r[q], 4).tolist(), np.round(o[q], 4).tolist()) for q in 'DS'})
    for r in b: print(r)
    (OUT / 'EX-GC193_recompute.json').write_text(json.dumps(dict(rate=a, box=b, wall_s=round(time.time() - t0, 1)), indent=1)); print(time.time() - t0)
