"""EX-GC129 (exploratory): nonlinear spinor-coupled counted Dirac-Kahler vacuum on the exact planar engine.
D_on = S d S^-1 - (S d S^-1)^+ + V_R + m, S = M^1/2 (Whitney Hodge mass matrix, symmetric root). V_R = sum_c P_c^+ C(c) P_c,
C(c) = SIGN/2 sum_{d, a<b} w_dab(c) L^d R_ab (exgc116.clifford), w_dab = e_d^mu w_mu,ab: frame components of the
Levi-Civita spin connection in symmetric gauge (e = g^1/2 per cell), w_mu,ab = antisym_ab e_a,nu (d_mu e_b^nu + Gamma^nu_mu,l e_b^l),
derivatives = centred differences of cell values (only z varies), everything at the cell centre; P_c interpolates the
cochain components to the cell centre ((1 + e^ik)/2 per direction the component does not span). First order = GC126's
consistent vertex. Design GC118 A (s = 1), mapped transverse grid a 0.9, Lz 64, Lt 12. LNO by cell shape.
Plan: spec/EX-GC129_plan.md. CVM, our construction.
  python src/exgc129.py gates | g0ref | run [stop_h]
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import itertools, json, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc104 as X, exgc108 as Z, exgc116 as G, exgc118 as H, exgc126 as P, exgc127s2 as E, exgc127s2c as C2
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC129'
AM = 0.9; LZ = 64; LT = 12; NC = E.NC
FL = [(round(m, 12), float(w)) for m, w in H.weights(H.SETS['A'])]
_S, LM, RM, LR, TAU = G.clifford()
R3 = 1 / 3
SIG = dict(CN=(-1, 0, 0, 1), CI=(-R3, -R3, -R3, 1), NI=(1, -R3, -R3, -R3))


def expm_sym(h):
    w, V = np.linalg.eigh(h); return (V * np.exp(w)) @ V.T


def sqrtm_sym(g, p=0.5):
    w, V = np.linalg.eigh(g); return (V * w ** p) @ V.T


KINDS = dict(tt=E.tt_g, gauge=E.gauge_g, **{k: (lambda s: (lambda f: expm_sym(f * np.diag(s))))(s) for k, s in SIG.items()})


def omega(gm, g0, gp):
    """Frame spin connection w[d, a, b] at a cell from the metrics of cells c-1, c, c+1 along z (dimension 0)."""
    dg = np.zeros((4, 4, 4)); dg[0] = (gp - gm) / 2                     # dg[mu] = d_mu g
    gi = np.linalg.inv(g0)
    Gam = 0.5 * (np.einsum('ns,msl->nml', gi, dg) + np.einsum('ns,lsm->nml', gi, dg) - np.einsum('ns,sml->nml', gi, dg))
    E0 = sqrtm_sym(g0); Ei = sqrtm_sym(g0, -0.5)                         # e^a_nu (rows a), e_b^nu (Ei[nu, b])
    dEi = np.zeros((4, 4, 4)); dEi[0] = (sqrtm_sym(gp, -0.5) - sqrtm_sym(gm, -0.5)) / 2
    w = np.einsum('an,mnb->mab', E0, dEi + np.einsum('nml,lb->mnb', Gam, Ei))   # w[mu, a, b]
    w = 0.5 * (w - w.transpose(0, 2, 1))
    return np.einsum('md,mab->dab', Ei, w)                                # frame index d = e_d^mu


def Cmat(wf):
    C = np.zeros((16, 16))
    for (d, a, b), M in LR.items():
        if wf[d, a, b] != 0: C = C + wf[d, a, b] * M
    return G.SIGN * 0.5 * C


def Vmat(k, gs):
    """Real-space (in z) V_R for transverse momentum k (3,), cell metrics gs (Lz, 4, 4)."""
    Lz = len(gs); n = NC * Lz; V = np.zeros((n, n), complex)
    tf = np.ones(NC, complex)
    for i in range(1, 4): tf *= np.where(TAU[:, i] == 0, (1 + np.exp(1j * k[i - 1])) / 2, 1)
    for c in range(Lz):
        Cc = Cmat(omega(gs[c - 1], gs[c], gs[(c + 1) % Lz]))
        if not np.any(Cc): continue
        Pm = np.zeros((NC, 2 * NC), complex)                              # local columns: cell c, cell c+1
        for a in range(NC):
            if TAU[a, 0] == 0: Pm[a, a] = 0.5 * tf[a]; Pm[a, NC + a] = 0.5 * tf[a]
            else: Pm[a, a] = tf[a]
        Bk = Pm.conj().T @ Cc @ Pm; idx = np.r_[c * NC:(c + 1) * NC, ((c + 1) % Lz) * NC:((c + 1) % Lz + 1) * NC]
        V[np.ix_(idx, idx)] += Bk
    return V


def ksym(Lt, a=AM, swap=False):
    """Transverse grid reduced by the reflections k_i -> -k_i (and x <-> y if swap): (k, multiplicity x weight). Exact for
    configurations with those symmetries (checked per family in gate G1d)."""
    cl = {}
    for t in itertools.product(range(Lt), repeat=3):
        key = [min(j, (-j) % Lt) for j in t]
        if swap: key[:2] = sorted(key[:2])
        key = tuple(key); cl[key] = cl.get(key, 0) + 1
    out = []
    for t, c in cl.items():
        u = np.array(t) * 2 * np.pi / Lt; out.append((u - a * np.sin(u), c * np.prod(1 - a * np.cos(u))))
    return out


SWAP = dict(tt=True, gauge=False, CN=True, CI=True, NI=True, flat=True)


def W_planar(gs, Lt, flav, a=AM, spin=True, ks=None, check=False):
    """Per-flavour W = -sum_k log|det(D_on + m)| over the transverse grid (weights c (1 - a cos u))."""
    Gs = np.array([X.gexact(E.S4, g) for g in gs]); out = np.zeros(len(flav)); ah = 0.0
    for k, cw in (C2.kset(Lt, a) if ks is None else ks):
        M, d = E.build(k, Gs); w, U = np.linalg.eigh(M)
        Sh = (U * np.sqrt(w)) @ U.conj().T; Smh = (U / np.sqrt(w)) @ U.conj().T; A = Sh @ d @ Smh; A = A - A.conj().T
        if spin: A = A + Vmat(k, gs)
        if check: ah = max(ah, np.abs(A + A.conj().T).max())
        lam = np.linalg.eigvalsh(1j * A)
        for j, (m, _) in enumerate(flav): out[j] += -cw * 0.5 * np.log(lam ** 2 + m * m).sum()
    return (out, ah) if check else out


# ---------------- gates ----------------
def linear_ref(m, L, q, e):
    old = G.VR; G.VR = P.VRp
    try: return G.resp(m, L, [q, 0, 0, 0], e, a=0.0)['Pi']
    finally: G.VR = old


def gates():
    t0 = time.process_time(); out = {}; fl = FL[:2]
    # G1a: constant metric = uniform formula (V_R vanishes)
    g = E.gauge_g(0.4); a = W_planar([g] * 8, 4, fl); b = C2.W_uniform(g, 8, 4, fl)
    out['G1a_rel'] = float(np.abs(a / b - 1).max())
    v = [np.abs(Cmat(omega(g, g, g))).max()]
    out['G1a_VR_const'] = float(max(v))
    # G1b: anti-Hermiticity at A 0.6 (gauge, NI), a few k
    ks = [(np.array([0.3, 0.7, 1.1]), 1.0), (np.array([2.0, -0.4, 0.9]), 1.0)]
    ah = []
    for lab in ('gauge', 'NI'):
        gs = [KINDS[lab](f) for f in E.profile(0.6, 16)]; _, x = W_planar(gs, 4, fl, ks=ks, check=True); ah.append(float(x))
    out['G1b_antiherm'] = max(ah)
    # G1c: linear limit vs exgc116.resp with GC126's vertex, L 8, a = 0, m 0.5, TT and CN
    L = 8; m = 0.5; q = 2 * np.pi / L; eps = 2e-3; rel = {}
    for lab, e in (('tt', np.array([[0, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 0]], float)), ('CN', np.diag(SIG['CN']).astype(float))):
        prof = lambda s: [expm_sym(s * np.cos(q * (c + 0.5)) * e) for c in range(L)]
        ks = [(np.array(t) * 2 * np.pi / L, 1.0) for t in itertools.product(range(L), repeat=3)]
        Wp, Wm, W0 = (W_planar(prof(s), L, [(m, 1)], a=0.0, ks=ks)[0] for s in (eps, -eps, 0.0))
        fd = (Wp + Wm - 2 * W0) / eps ** 2 / (L ** 4 / 2); ref = linear_ref(m, L, q, e)
        rel[lab] = dict(fd=fd, ref=ref, rel=abs(fd / ref - 1), rel_neg=abs(fd / -ref - 1))
    out['G1c'] = rel
    # G1d: symmetry-reduced transverse sum = full conjugate-paired sum, A 0.6, Lz 16, Lt 4 (each family)
    g1d = {}
    for lab in ('tt', 'gauge', 'CN', 'CI', 'NI'):
        gs = [KINDS[lab](f) for f in E.profile(0.6, 16)]
        full = W_planar(gs, 4, fl); red = W_planar(gs, 4, fl, ks=ksym(4, AM, SWAP[lab])); g1d[lab] = float(np.abs(red / full - 1).max())
    out['G1d_rel'] = g1d
    out['pass'] = bool(max(g1d.values()) <= 1e-12 and out['G1a_rel'] <= 1e-12 and out['G1a_VR_const'] == 0 and out['G1b_antiherm'] <= 1e-13
                       and all(min(r['rel'], r['rel_neg']) <= 1e-4 for r in rel.values()))
    out['cpu_s'] = time.process_time() - t0; out['meta'] = Z.meta(); return out


def _g0job(j):
    m, q = j; t0 = time.process_time(); e = np.zeros((4, 4)); e[1, 2] = e[2, 1] = 1.0
    old = G.VR; G.VR = P.VRp
    try: r = G.resp(m, 20, [q, 0, 0, 0], e, a=AM)
    finally: G.VR = old
    return dict(m=m, q=q, resp=r, cpu_s=time.process_time() - t0)


def g0ref():
    """Linear-engine (GC126 vertex) balanced TT stiffness of design A at q = 2 pi/64, L 20, mapped a 0.9, per q-hat^2."""
    q = 2 * np.pi / LZ; J = [(m, x) for m, _ in FL for x in (q, 0.0)]
    with Pool(int(os.environ.get('MODELG_WORKERS', 4))) as pool: R = pool.map(_g0job, J)
    d = {(r['m'], r['q']): r for r in R}; w = dict(FL)
    K = sum(w[m] * (d[(m, q)]['resp']['Pi'] - d[(m, 0.0)]['resp']['Pi']) for m in w) / (4 * np.sin(q / 2) ** 2)
    out = dict(K_ref=K, per_flavour={str(m): [d[(m, q)]['resp'], d[(m, 0.0)]['resp']] for m in w}, L=20, a=AM, q=q,
               cpu_s=sum(r['cpu_s'] for r in R), meta=Z.meta())
    (OUT / 'G0_reference.json').write_text(json.dumps(out, indent=1, default=float)); print('K_ref', K, 'cpu', out['cpu_s'])


if __name__ == '__main__' and sys.argv[1] == 'g0ref':
    OUT.mkdir(parents=True, exist_ok=True); g0ref()
if __name__ == '__main__' and sys.argv[1] == 'gates':
    OUT.mkdir(parents=True, exist_ok=True); r = gates(); print(json.dumps(r, indent=1, default=float))
    (OUT / 'gates.json').write_text(json.dumps(r, indent=1, default=float))


# ---------------- production ----------------
SIGNED = ('CN', 'CI', 'NI')            # diagonal families: z and t are not equivalent on the planar grid, keep the sign of f
CFG1 = [('tt', 0.05, LT)]
CFG2 = [(k, 0.05, LT) for k in ('gauge', 'CN', 'CI', 'NI')] + [(k, 0.6, LT) for k in ('tt', 'gauge', 'CN', 'NI')] \
    + [('tt', 0.05, 10), ('CN', 0.05, 10)]


def shapes(lab, A):
    fs = E.profile(A, LZ)
    return sorted({round(float(f), 12) if lab in SIGNED else round(abs(float(f)), 12) for f in fs})


def ukey(lab, f): return round(float(f), 12) if lab in SIGNED else round(abs(float(f)), 12)


def phase(p):
    cfg = CFG1 if p == 1 else CFG2
    J = [('cfg', lab, A, lt) for lab, A, lt in cfg]
    U = sorted({('uni', lab, f, lt) for lab, A, lt in cfg for f in shapes(lab, A)})
    if p == 1: U = [('uni', 'flat', 0.0, LT), ('uni', 'flat', 0.0, 10)] + U
    return J + U


def name(j): return f"{j[0]}_{j[1]}_A{j[2]:.12f}_Lt{j[3]}.json"


def job(j):
    kind, lab, A, lt = j; t0 = time.process_time(); mk = KINDS.get(lab, lambda f: np.eye(4))
    if kind == 'cfg': W = W_planar([mk(f) for f in E.profile(A, LZ)], lt, FL, ks=ksym(lt, AM, SWAP[lab]))
    else: W = C2.W_uniform(mk(A), LZ, lt, FL, a=AM)
    return dict(kind=kind, label=lab, A=A, Lt=lt, Lz=LZ, a=AM, masses=[m for m, _ in FL], weights=[w for _, w in FL],
                W=W.tolist(), cpu_s=time.process_time() - t0, meta=Z.meta())


def load():
    return {(r['kind'], r['label'], round(r['A'], 12), r['Lt']): r for r in (json.loads(p.read_text()) for p in (OUT / 'records').glob('*.json'))}


def tot(r): return float(np.dot(r['weights'], r['W']))


def dW(rec, lab, A, lt, raw=False):
    """LNO cost per site (or raw: minus the flat vacuum), weighted over flavours."""
    N = LZ * lt ** 3; c = tot(rec[('cfg', lab, A, lt)])
    if raw: return (c - tot(rec[('uni', 'flat', 0.0, lt)])) / N
    us = [tot(rec[('uni', lab, ukey(lab, f), lt)]) for f in E.profile(A, LZ)]
    return (c - sum(us) / LZ) / N


def run(stop_h=5.6):
    REC = OUT / 'records'; REC.mkdir(parents=True, exist_ok=True)
    used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600
    used += sum(json.loads((OUT / f).read_text())['cpu_s'] for f in ('gates.json', 'G0_reference.json')) / 3600
    for p in (1, 2):
        todo = [j for j in phase(p) if not (REC / name(j)).exists()]
        todo.sort(key=lambda j: j[0] != 'cfg'); print('phase', p, 'todo', len(todo), 'used', used, flush=True)
        with Pool(int(os.environ.get('MODELG_WORKERS', 4))) as pool:
            for res in pool.imap_unordered(job, todo):
                j = (res['kind'], res['label'], res['A'], res['Lt']); (REC / name(j)).write_text(json.dumps(res) + '\n')
                used += res['cpu_s'] / 3600; print(name(j), 'cpu %.0f used %.3f' % (res['cpu_s'], used), flush=True)
                if used > stop_h: print('STOP: in-run cap reached', flush=True); pool.terminate(); return
        if p == 1:
            ref = json.loads((OUT / 'G0_reference.json').read_text())['K_ref']
            t = dW(load(), 'tt', 0.05, LT); K = t / (4 * np.sin(np.pi / LZ) ** 2 * 0.05 ** 2 / 4); ok = bool(t > 0 and abs(K / ref - 1) <= 0.03)
            (OUT / 'G0.json').write_text(json.dumps(dict(tt_LNO_A005=t, K_planar=K, K_ref=ref, rel=K / ref - 1, passed=ok)))
            print('G0 K_planar', K, 'K_ref', ref, 'rel', K / ref - 1, flush=True)
            if not ok: print('G0 FAIL: phase 2 not run', flush=True); return


if __name__ == '__main__' and sys.argv[1] == 'run':
    run(float(sys.argv[2]) if len(sys.argv) > 2 else 5.6)
