"""EX-GC130 (exploratory): free frame and free connection in the counted spinor vacuum (GC129 construction).
Part A: each cell carries a frame e_c = Lam_c g_c^1/2. Hodge part from g only; spin term computed from the Levi-Civita
connection of the frame e (GC129 formula with e, e^-1), expressed in the symmetric-gauge field basis by conjugating with
U_c = action of Lam_c on the 16 form components. Local rotations Lam(z) = exp(theta(z) J) in planes zx and xy.
Part B: flat metric plus axial torsion T(c) = b_d(c) L^d L^5, same cell-centre placement P_c as V_R.
Plan: spec/EX-GC130_plan.md. CVM, our construction.
  python src/exgc130.py gates | run [stop_h]
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import itertools, json, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np
from scipy.linalg import expm
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc104 as X, exgc108 as Z, exgc127s2 as E, exgc127s2c as C2, exgc129 as K
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC130'
AM, LZ, NC, FL = K.AM, K.LZ, K.NC, K.FL
_S, LM, RM, LR, TAU = K._S, K.LM, K.RM, K.LR, K.TAU
L5 = LM[0] @ LM[1] @ LM[2] @ LM[3]
EXT = [np.zeros((NC, NC)) for _ in range(4)]
for u, l, i, s in _S['ups']: EXT[i][u, l] = s                             # exterior multiplication dx^i ^
PLANES = dict(zx=(0, 1), xy=(1, 2))
B_T = 0.01                                                                 # torsion amplitude (Part B)
CONJ = 'UtCU'                                                              # frame-basis convention, fixed by gate G2


def Jgen(plane):
    a, b = PLANES[plane]; J = np.zeros((4, 4)); J[a, b] = 1.0; J[b, a] = -1.0; return J


def Jform(J):
    return sum(J[a, b] * EXT[a] @ EXT[b].T for a in range(4) for b in range(4) if J[a, b] != 0)


def omega_frame(em, e0, ep, gm, g0, gp):
    """Frame spin connection w[d, a, b] of the frame e (rows = frame index) at a cell, from cells c-1, c, c+1 along z."""
    dg = np.zeros((4, 4, 4)); dg[0] = (gp - gm) / 2
    gi = np.linalg.inv(g0)
    Gam = 0.5 * (np.einsum('ns,msl->nml', gi, dg) + np.einsum('ns,lsm->nml', gi, dg) - np.einsum('ns,sml->nml', gi, dg))
    Ei = np.linalg.inv(e0); dEi = np.zeros((4, 4, 4)); dEi[0] = (np.linalg.inv(ep) - np.linalg.inv(em)) / 2
    w = np.einsum('an,mnb->mab', e0, dEi + np.einsum('nml,lb->mnb', Gam, Ei))
    w = 0.5 * (w - w.transpose(0, 2, 1))
    return np.einsum('md,mab->dab', Ei, w)


def cellops(gs, thetas=None, J=None, bs=None, conj=None):
    """Per-cell 16x16 operators at the cell centre (before P_c): conjugated spin term plus torsion."""
    conj = CONJ if conj is None else conj; Lz = len(gs); out = []
    if thetas is None:
        es = [K.sqrtm_sym(g) for g in gs]; Us = [None] * Lz
    else:
        Lams = [expm(t * J) for t in thetas]; Jf = Jform(J)
        es = [Lam @ K.sqrtm_sym(g) for Lam, g in zip(Lams, gs)]; Us = [expm(t * Jf) for t in thetas]
    for c in range(Lz):
        Cc = K.Cmat(omega_frame(es[c - 1], es[c], es[(c + 1) % Lz], gs[c - 1], gs[c], gs[(c + 1) % Lz]))
        if Us[c] is not None:
            U = Us[c]; Cc = U.T @ Cc @ U if conj == 'UtCU' else U @ Cc @ U.T
        if bs is not None:
            Cc = Cc + sum(bs[c][d] * LM[d] @ L5 for d in range(4) if bs[c][d] != 0)
        out.append(Cc)
    return out


def Vmat(k, Cs):
    Lz = len(Cs); n = NC * Lz; V = np.zeros((n, n), complex)
    tf = np.ones(NC, complex)
    for i in range(1, 4): tf *= np.where(TAU[:, i] == 0, (1 + np.exp(1j * k[i - 1])) / 2, 1)
    Pm = np.zeros((NC, 2 * NC), complex)
    for a in range(NC):
        if TAU[a, 0] == 0: Pm[a, a] = 0.5 * tf[a]; Pm[a, NC + a] = 0.5 * tf[a]
        else: Pm[a, a] = tf[a]
    for c in range(Lz):
        if not np.any(Cs[c]): continue
        Bk = Pm.conj().T @ Cs[c] @ Pm; idx = np.r_[c * NC:(c + 1) * NC, ((c + 1) % Lz) * NC:((c + 1) % Lz + 1) * NC]
        V[np.ix_(idx, idx)] += Bk
    return V


def W_planar(gs, Lt, flav, Cs, a=AM, ks=None, check=False, route='eig'):
    Gs = np.array([X.gexact(E.S4, g) for g in gs]); out = np.zeros(len(flav)); ah = 0.0; n = NC * len(gs)
    for k, cw in (C2.kset(Lt, a) if ks is None else ks):
        M, d = E.build(k, Gs); w, U = np.linalg.eigh(M)
        Sh = (U * np.sqrt(w)) @ U.conj().T; Smh = (U / np.sqrt(w)) @ U.conj().T; A = Sh @ d @ Smh; A = A - A.conj().T
        A = A + Vmat(k, Cs)
        if check: ah = max(ah, np.abs(A + A.conj().T).max())
        if route == 'eig':
            lam = np.linalg.eigvalsh(1j * A)
            for j, (m, _) in enumerate(flav): out[j] += -cw * 0.5 * np.log(lam ** 2 + m * m).sum()
        else:
            for j, (m, _) in enumerate(flav): out[j] += -cw * np.linalg.slogdet(A + m * np.eye(n))[1]
    return (out, ah) if check else out


def W_uniform_b(b, Lz, Lt, flav, a=AM):
    """Flat metric, constant axial torsion b (4,), Bloch in all four directions on the planar grid (Lz x mapped Lt^3)."""
    G = X.gexact(E.S4, np.eye(4)); u = np.array(list(itertools.product(range(Lt), repeat=3))) * 2 * np.pi / Lt
    kt = u - a * np.sin(u); wt = np.prod(1 - a * np.cos(u), 1); tot = np.zeros(len(flav))
    T = sum(b[d] * LM[d] @ L5 for d in range(4))
    for iz in range(Lz):
        p = np.column_stack([np.full(len(kt), 2 * np.pi * iz / Lz), kt])
        dd = X.dmat(E.S4, p); Bg = C2.Y.Bgen('W', 4, p, np.zeros(4), G)
        w, V = np.linalg.eigh(Bg)
        Mh = V @ (np.sqrt(w)[:, :, None] * X.adj(V)); Mmh = V @ ((1 / np.sqrt(w))[:, :, None] * X.adj(V)); Sg = Mh @ dd @ Mmh
        f = np.prod(np.where(TAU[None, :, :] == 0, (1 + np.exp(1j * p))[:, None, :] / 2, 1), 2)      # (N, 16)
        Tk = f.conj()[:, :, None] * T[None] * f[:, None, :]
        A = Sg - X.adj(Sg) + Tk
        for j, (m, _) in enumerate(flav): tot[j] += -(wt * np.linalg.slogdet(A + m * np.eye(NC))[1]).sum()
    return tot


# ---------------- configurations ----------------
def config(lab, A, Lz=LZ):
    """(gs, Cs) for a family label at amplitude A."""
    fs = E.profile(A, Lz); flat = [np.eye(4)] * Lz
    if lab == 'flat': return flat, cellops(flat)
    if lab.startswith('rot_'): return flat, cellops(flat, fs, Jgen(lab[4:]))
    if lab == 'tt': gs = [E.tt_g(f) for f in fs]; return gs, cellops(gs)
    if lab == 'ttxy': gs = [E.tt_g(f) for f in fs]; return gs, cellops(gs, fs, Jgen('xy'))
    if lab in ('tor_z', 'tor_x'):
        d = 0 if lab == 'tor_z' else 1; bs = [np.eye(4)[d] * f for f in fs]; return flat, cellops(flat, bs=bs)
    raise ValueError(lab)


# ---------------- gates ----------------
def gates():
    t0 = time.process_time(); out = {}; fl = FL[:2]
    # G1: Lambda = 1 path = GC129 W_planar (Lz 16, Lt 4, TT A 0.6)
    gs = [E.tt_g(f) for f in E.profile(0.6, 16)]
    a = W_planar(gs, 4, fl, cellops(gs)); b = K.W_planar(gs, 4, fl)
    out['G1_rel'] = float(np.abs(a / b - 1).max())
    # G2: constant rotation (angle 0.6, both planes) on TT A 0.6 is exact; both conventions reported
    g2 = {}
    for conj in ('UtCU', 'UCUt'):
        for pl in PLANES:
            c = W_planar(gs, 4, fl, cellops(gs, [0.6] * 16, Jgen(pl), conj=conj)); g2[f'{conj}_{pl}'] = float(np.abs(c / b - 1).max())
    out['G2_rel'] = g2
    # G3: anti-Hermiticity at the largest amplitudes
    ks = [(np.array([0.3, 0.7, 1.1]), 1.0), (np.array([2.0, -0.4, 0.9]), 1.0)]; ah = []
    for lab, A in (('rot_zx', 0.6), ('rot_xy', 0.6), ('ttxy', 0.6), ('tor_z', 0.05), ('tor_x', 0.05)):
        g, C = config(lab, A, 16); ah.append(float(W_planar(g, 4, fl, C, ks=ks, check=True)[1]))
    out['G3_antiherm'] = max(ah)
    # G4: uniform-b momentum formula = planar engine with constant b (Lz 8, Lt 4)
    g4 = []
    for d in (0, 1):
        bv = np.eye(4)[d] * 0.05; flat = [np.eye(4)] * 8
        p = W_planar(flat, 4, fl, cellops(flat, bs=[bv] * 8)); u = W_uniform_b(bv, 8, 4, fl); g4.append(float(np.abs(p / u - 1).max()))
    out['G4_rel'] = g4
    # G5: symmetry reductions per family (Lz 16, Lt 4, A 0.6; torsion 0.05)
    g5 = {}
    for lab, A in (('flat', 0.0), ('tt', 0.6), ('rot_zx', 0.6), ('rot_xy', 0.6), ('ttxy', 0.6), ('tor_z', 0.05), ('tor_x', 0.05)):
        g, C = config(lab, A, 16); full = W_planar(g, 4, fl, C)
        for sw in (False, True):
            red = W_planar(g, 4, fl, C, ks=K.ksym(4, AM, sw)); g5[f'{lab}_swap{int(sw)}'] = float(np.abs(red / full - 1).max())
    out['G5_rel'] = g5
    out['cpu_s'] = time.process_time() - t0; out['meta'] = Z.meta(); return out


if __name__ == '__main__' and sys.argv[1] == 'gates':
    OUT.mkdir(parents=True, exist_ok=True); r = gates(); print(json.dumps(r, indent=1, default=float))
    (OUT / 'gates.json').write_text(json.dumps(r, indent=1, default=float))


# ---------------- production ----------------
LTA, LTB = 14, 12
SWAP = {}                                                                  # filled from gates.json (G5), before production
JOBS_B = [('cfg', 'flat', 0.0, LTB), ('cfg', 'tor_z', B_T, LTB), ('cfg', 'tor_x', B_T, LTB), ('uni', 'tor_z', B_T, LTB), ('uni', 'tor_x', B_T, LTB),
          ('uni', 'flat', 0.0, LTB)]
JOBS_A = [('cfg', 'flat', 0.0, LTA), ('cfg', 'rot_zx', 0.05, LTA), ('cfg', 'rot_xy', 0.05, LTA), ('cfg', 'rot_zx', 0.6, LTA),
          ('cfg', 'rot_xy', 0.6, LTA), ('cfg', 'ttxy', 0.05, LTA), ('cfg', 'tt', 0.05, LTA), ('cfg', 'rot_zx', 0.05, LTB)]


def name(j): return f"{j[0]}_{j[1]}_A{j[2]:.12f}_Lt{j[3]}.json"


def kred(lab, lt):
    g = json.loads((OUT / 'gates.json').read_text())['G5_rel']; best = None
    for sw in (True, False):
        if g.get(f'{lab}_swap{int(sw)}', 1) <= 1e-12: best = K.ksym(lt, AM, sw); break
    return best                                                            # None = full conjugate-paired sum


def job(j):
    kind, lab, A, lt = j; t0 = time.process_time()
    if kind == 'cfg':
        gs, Cs = config(lab, A); W = W_planar(gs, lt, FL, Cs, ks=kred(lab, lt))
    else:
        d = {'tor_z': 0, 'tor_x': 1}.get(lab); W = W_uniform_b(np.eye(4)[d] * A if d is not None else np.zeros(4), LZ, lt, FL)
    return dict(kind=kind, label=lab, A=A, Lt=lt, Lz=LZ, a=AM, masses=[m for m, _ in FL], weights=[w for _, w in FL],
                W=W.tolist(), cpu_s=time.process_time() - t0, meta=Z.meta())


def run(stop_h=5.2):
    REC = OUT / 'records'; REC.mkdir(parents=True, exist_ok=True)
    used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600
    used += json.loads((OUT / 'gates.json').read_text())['cpu_s'] / 3600
    dev = OUT / 'dev_cpu.json'
    if dev.exists(): used += json.loads(dev.read_text())['cpu_s'] / 3600
    todo = [j for j in JOBS_B + JOBS_A if not (REC / name(j)).exists()]
    print('todo', len(todo), 'used', used, flush=True)
    with Pool(int(os.environ.get('MODELG_WORKERS', 4))) as pool:
        for res in pool.imap(job, todo):
            j = (res['kind'], res['label'], res['A'], res['Lt']); (REC / name(j)).write_text(json.dumps(res) + '\n')
            used += res['cpu_s'] / 3600; print(name(j), 'cpu %.0f used %.3f' % (res['cpu_s'], used), flush=True)
            if used > stop_h: print('STOP: in-run cap reached', flush=True); pool.terminate(); return


if __name__ == '__main__' and sys.argv[1] == 'run':
    run(float(sys.argv[2]) if len(sys.argv) > 2 else 5.2)
