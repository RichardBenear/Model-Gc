"""EX-GC160 corner check (Codex review follow-up, exploratory): exact signed ln det change for a cosine axial-torsion
pattern b(c) = B e cos(q.c), q = (2 pi n / L)(1,1,1,1), on the full uniform antiperiodic grid (construction A, GC130
settings, design A, cell-centre placement). Momenta are grouped into orbits {k + j q}; the operator is block-cyclic on each
orbit, so  Delta ln det = sum_orbits ln det(1 + G0 V)  exactly. At the corner (n = L/2) cos(q.c) = (-1)^(sum c) and each
orbit is the pair (k, k + pi 1), counted once. No second-order formula is used for the direct numbers.

Cost per site W = -Re ln det / L^4; W(B) - W(0) = c K B^2 + O(B^4), c = 1/2 for n = 0 or L/2, 1/4 otherwise.
K is estimated from (W(B) + W(-B) - 2 W(0)) / (2 c B^2) at B = 0.04, 0.02, 0.01, 0.005, Richardson-extrapolated in B^2.
Also returns the momentum-space second-order value  K = Re < tr[H(k) T H(k+q) T] >  for the same flavours.
  python src/exgc160_corner.py            (writes results/EX-GC160/corner/corner.json)
CVM, our construction.
"""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
import itertools, json, math, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc104 as X, exgc108 as Z, exgc127s2 as E, exgc127s2c as C2
import exgc160 as G
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC160/corner'
NC, TAU, FL = G.NC, G.TAU, G.FL
BS = (0.04, 0.02, 0.01, 0.005)


def Aparts(p):
    """A(k) = Sg - Sg^dag and the cell-centre factor f(k) (diagonal of F), as in exgc160.Hmats."""
    dd = X.dmat(E.S4, p); Bg = C2.Y.Bgen('W', 4, p, np.zeros(4), G.G0)
    w, V = np.linalg.eigh(Bg)
    Mh = V @ (np.sqrt(w)[:, :, None] * X.adj(V)); Mmh = V @ ((1 / np.sqrt(w))[:, :, None] * X.adj(V)); Sg = Mh @ dd @ Mmh
    f = np.prod(np.where(TAU[None, :, :] == 0, (1 + np.exp(1j * p))[:, None, :] / 2, 1), 2)
    return Sg - X.adj(Sg), f


def chunk(args):
    L, n, reps, e, flav = args; t0 = time.process_time()
    k1 = 2 * np.pi * (np.arange(L) + 0.5) / L; g = math.gcd(n, L) if n else L; ell = L // g
    T = G.Tvert(e); I = np.eye(NC); nr = len(reps)
    idx = [(reps + j * n) % L for j in range(ell)]
    parts = [Aparts(k1[ix]) for ix in idx]                                  # per orbit position
    Vb = {}                                                                   # coupling blocks, B = 1
    for j in range(ell):
        for s in ((1, -1) if ell > 2 else ((1,) if ell == 2 else (0,))):
            jj = (j + s) % ell; fr = parts[jj][1]; fc = parts[j][1]
            blk = (0.5 if ell > 2 else 1.0) * fr.conj()[:, :, None] * T[None] * fc[:, None, :]
            Vb[(jj, j)] = Vb.get((jj, j), 0) + blk
    W = np.zeros((len(flav), len(BS), 2)); K2 = np.zeros(len(flav))
    for a, (m, _) in enumerate(flav):
        Gs = [np.linalg.inv(parts[j][0] + m * I) for j in range(ell)]
        GV = np.zeros((nr, ell * NC, ell * NC), complex)
        for (r, c), blk in Vb.items():
            GV[:, r * NC:(r + 1) * NC, c * NC:(c + 1) * NC] = Gs[r] @ blk
        Id = np.eye(ell * NC)
        for b, B in enumerate(BS):
            for s, sg in enumerate((1, -1)):
                sgn, ld = np.linalg.slogdet(Id + sg * B * GV)
                W[a, b, s] = -(ld.sum() + 0.0)                                 # -Re ln det (|det| part)
        # second-order momentum formula, K = Re < tr[H(k) T H(k+q) T] > (q-shift one step along the orbit)
        tot = 0.0
        for j in range(ell):
            jn = (j + 1) % ell
            Ha = parts[j][1][:, :, None] * Gs[j] * parts[j][1].conj()[:, None, :]
            Hb = parts[jn][1][:, :, None] * Gs[jn] * parts[jn][1].conj()[:, None, :]
            tot += np.einsum('nab,nba->', Ha @ T, Hb @ T).real
        K2[a] = tot
    return W, K2, time.process_time() - t0


def case(L, n, e, s=1.0, workers=4, per=2048):
    flav = [(m * s, c) for m, c in FL]
    g = math.gcd(n, L) if n else L
    grid = np.array(list(itertools.product(range(L), repeat=4)))
    reps = grid[grid[:, 0] < g]
    jobs = [(L, n, reps[i:i + per], e, flav) for i in range(0, len(reps), per)]
    with Pool(workers) as pool: res = pool.map(chunk, jobs)
    W = sum(r[0] for r in res) / L ** 4; K2 = sum(r[1] for r in res) / L ** 4; cpu = sum(r[2] for r in res)
    c = 0.5 if n in (0, L // 2) else 0.25
    Kb = (W[:, :, 0] + W[:, :, 1]) / (2 * c * np.array(BS) ** 2)           # (flav, B); W(0) = 0 by construction
    Krich = (4 * Kb[:, 1:] - Kb[:, :-1]) / 3                                  # pairs (B, B/2)
    odd = (W[:, :, 0] - W[:, :, 1]) / 2
    w = np.array([cc for _, cc in flav])
    return dict(L=L, n=n, s=s, e=list(map(float, e)), q_component=2 * np.pi * n / L, c=c, B=list(BS),
                masses=[m for m, _ in flav], weights=list(w),
                K_direct_perB=Kb.tolist(), K_direct_rich=Krich.tolist(), K_direct=Krich[:, -1].tolist(),
                K_direct_comb_perB=(w @ Kb).tolist(), K_direct_comb_rich=(w @ Krich).tolist(),
                K_mom=K2.tolist(), K_mom_comb=float(w @ K2), odd_part_max=float(np.abs(odd).max()), cpu_s=cpu)


if __name__ == '__main__':
    OUT.mkdir(parents=True, exist_ok=True); Wk = int(os.environ.get('MODELG_WORKERS', 4))
    eL = np.ones(4) / 2; eT = np.array([1, -1, 0, 0]) / np.sqrt(2)
    plan = [('X1_uniform_L16_L', 16, 0, eL, 1.0), ('X2_n6_L16_L', 16, 6, eL, 1.0),
            ('X3_corner_L16_L', 16, 8, eL, 1.0), ('X3_corner_L16_T', 16, 8, eT, 1.0), ('X3_corner_L24_L', 24, 12, eL, 1.0),
            ('S_corner_L8_s1_L', 8, 4, eL, 1.0), ('S_corner_L16_s0.5_L', 16, 8, eL, 0.5),
            ('S_corner_L12_s1_L', 12, 6, eL, 1.0), ('S_corner_L24_s0.5_L', 24, 12, eL, 0.5)]
    only = sys.argv[1:]
    fn = OUT / 'corner.json'; res = json.loads(fn.read_text()) if fn.exists() else {}
    for lab, L, n, e, s in plan:
        if (only and lab not in only) or lab in res: continue
        t0 = time.time(); r = case(L, n, e, s, workers=Wk); r['wall_s'] = time.time() - t0; r['meta'] = Z.meta()
        res[lab] = r; fn.write_text(json.dumps(res, indent=1) + '\n')
        print(lab, 'comb direct %.6e  mom %.6e  cpu %.0f s' % (r['K_direct_comb_rich'][-1], r['K_mom_comb'], r['cpu_s']), flush=True)
