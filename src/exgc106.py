"""EX-GC106 (exploratory): the Whitney (Galerkin) Hodge rule W at small external momentum (Part A, space-only sea, D = 3)
and in the Euclidean 4D counted sea (Part B, D = 4).
General Bloch engine: flat mass matrix M0(p) diagonal (rule W: prod_{i not in I} (2 + cos p_i)/3; rule F: 1), metric
perturbation M = M0 + eps M1 + eps^2 M2 (cube-constant metric, profile cos(q.(y + h))), exact second-order expansion of
M^(1/2) and M^(-1/2) (Daleckii-Krein / Sylvester with diagonal M0), S = M^(1/2) d M^(-1/2).
  Part A: H = S + S^+ + m Gamma; Pi = contact + pair, kappa_t, spectral weights for D_R(omega) (pole, residue).
  Part B: D_g = S - S^+, W = -ln det(D_g + m); Pi_E = (-tr G V2 + tr G V1 G V1)/sd.
Rule F reduces exactly to GC104's formulas (checked against GC104/GC105 records).
Plan: spec/EX-GC106_plan.md. Our construction; not LaViolette's Model G and not Chain Theory.
  python src/exgc106.py checks | dev | runA | runB
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import json, platform, sys, time
from functools import lru_cache
from multiprocessing import Pool
from pathlib import Path
import numpy as np, scipy
from scipy.optimize import brentq
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc104 as X
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC106'
CHUNK = 1 << 12
QA = (0.01, 0.02, 0.03, 0.04); LPA = (48, 64); MA = (0.2,)
MB = (0.2, 0.5); LB = (12, 16); JB = (0, 1, 2, 3)


def meta():
    return dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)


# ---------------- mass-operator Bloch matrices, per-dimension factorised ----------------
@lru_cache(None)
def types(D, rule):
    """(n, n, D) per-dimension factor type for each same-degree pair; -1 marks cross-degree pairs."""
    S = X.lat(D); n = S['n']; T = -np.ones((n, n, D), int)
    for a in range(n):
        for b in range(n):
            if S['deg'][a] != S['deg'][b]: continue
            for i in range(D):
                oa, ob = i in S['orient'][a], i in S['orient'][b]
                if oa and ob: T[a, b, i] = 0
                elif ob: T[a, b, i] = 1                        # a free only
                elif oa: T[a, b, i] = 2                        # b free only
                elif rule == 'W': T[a, b, i] = 3
                else: T[a, b, i] = 4 if a == b else 5
    return T


def Bgen(rule, D, p, t, Gm):
    """Bloch matrix (p -> p + t) of the cube-sum mass operator with per-pair metric factors Gm (n x n)."""
    T = types(D, rule); n = T.shape[0]; t = np.asarray(t, float); pt = p + t
    e_a = np.exp(-1j * pt); e_b = np.exp(1j * p); e_t = np.exp(-1j * t)[None, :]
    F = np.stack([np.ones_like(e_a), (1 + e_a) / 2, (1 + e_b) / 2, (1 + e_t) / 3 + (e_b + e_a) / 6, (1 + e_t) / 2 + 0 * e_a, (1 + e_a) * (1 + e_b) / 4], 1)  # (N, 6, D)
    Tc = np.where(T < 0, 0, T); B = np.ones((len(p), n, n), complex)
    for i in range(D): B *= F[:, Tc[:, :, i], i]
    mask = (T[:, :, 0] >= 0) * np.asarray(Gm)
    return B * mask[None] * np.exp(0.5j * t.sum())


def flat_mu(rule, D, p):
    """Diagonal of the flat mass matrix M0(p) (n entries per p)."""
    S = X.lat(D)
    if rule == 'F': return np.ones((len(p), S['n']))
    f = (2 + np.cos(p)) / 3
    return np.stack([np.prod(f[:, [i for i in range(D) if i not in S['orient'][a]]], 1) for a in range(S['n'])], 1)


def Ehat2(rule, p):
    return (4 * np.sin(p / 2) ** 2 / ((2 + np.cos(p)) / 3 if rule == 'W' else 1)).sum(1)


# ---------------- perturbative pieces ----------------
def pieces(rule, D, p, q, G1, G2, zero):
    """S0(p); per transfer t: (S1: p -> p+t, Sb: p+t -> p, pt, rt); Spp = 2 S2 (zero transfer)."""
    S = X.lat(D); f1 = 1.0 if zero else 0.5; d0 = X.dmat(S, p); r = np.sqrt(flat_mu(rule, D, p)); ir = 1 / r
    S0 = r[:, :, None] * d0 * ir[:, None, :]
    RR = 0; QRQ = 0; RdQ = 0; fo = {}
    for t in ([np.zeros_like(q)] if zero else [q, -q]):
        pt = p + t; dt = X.dmat(S, pt); rt = np.sqrt(flat_mu(rule, D, pt)); irt = 1 / rt
        M1 = f1 * Bgen(rule, D, p, t, G1); Mb = f1 * Bgen(rule, D, pt, -t, G1)
        R1 = M1 / (rt[:, :, None] + r[:, None, :]); Rb = Mb / (r[:, :, None] + rt[:, None, :])
        Q1 = -R1 * irt[:, :, None] * ir[:, None, :]; Qb = -Rb * ir[:, :, None] * irt[:, None, :]
        S1 = R1 @ (d0 * ir[:, None, :]) + (rt[:, :, None] * dt) @ Q1
        Sb = Rb @ (dt * irt[:, None, :]) + (r[:, :, None] * d0) @ Qb
        RR = RR + Rb @ R1; QRQ = QRQ + (Rb * irt[:, None, :]) @ R1; RdQ = RdQ + Rb @ dt @ Q1
        fo[tuple(t)] = (S1, Sb, pt, rt)
    M2 = (1.0 if zero else 0.5) * Bgen(rule, D, p, np.zeros_like(q), G2)
    R2 = (M2 - RR) / (r[:, :, None] + r[:, None, :])
    Q2 = (-R2 + QRQ) * ir[:, :, None] * ir[:, None, :]
    S2 = R2 @ (d0 * ir[:, None, :]) + RdQ + (r[:, :, None] * d0) @ Q2
    return S0, fo, 2 * S2


# ---------------- responses ----------------
def respH(rule, m, Lp, q, e, keep=False):
    """Part A (D = 3), one tensor: contact, pair, Pi, kappa_t (/sd); optionally spectral weights g, Delta (/sd)."""
    S = X.lat(3); q = np.asarray(q, float); zero = not np.any(q); N = Lp ** 3; I8 = np.eye(8); G1, G2 = X.gf(3, e)
    con = pr = kt = 0.0; gs, Ds = [], []
    for lo in range(0, N, CHUNK):
        p = X.pgrid(Lp, 3, lo, min(N, lo + CHUNK)); S0, fo, Spp = pieces(rule, 3, p, q, G1, G2, zero)
        E0 = np.sqrt(Ehat2(rule, p) + m * m); Pm = 0.5 * (I8 - (S0 + X.adj(S0) + m * S['Gam']) / E0[:, None, None])
        con += np.real(X.tr2(Pm, Spp + X.adj(Spp)))
        for t, (S1, Sb, pt, rt) in fo.items():
            dt = X.dmat(S, pt); S0t = rt[:, :, None] * dt / rt[:, None, :]; Et = np.sqrt(Ehat2(rule, pt) + m * m)
            Pp = 0.5 * (I8 + (S0t + X.adj(S0t) + m * S['Gam']) / Et[:, None, None]); H1 = S1 + X.adj(Sb)
            g = np.real(((Pp @ H1 @ Pm) * np.conj(H1)).sum((1, 2))); Dl = E0 + Et
            pr += -2 * (g / Dl).sum(); kt += 2 * (g / Dl ** 3).sum()
            if keep: gs.append(g); Ds.append(Dl)
    sd = N if zero else N / 2
    out = dict(contact=con / sd, pair=pr / sd, Pi=(con + pr) / sd, kappa_t=kt / sd)
    if keep: out['g'] = np.concatenate(gs) / sd; out['Delta'] = np.concatenate(Ds)
    return out


def respE(rule, D, m, L, q, es):
    """Part B (Euclidean), bilinear in tensors es: Pi_AB = W''_AB/sd, split into contact (-tr G V2) and pair (tr G V1 G V1)."""
    S = X.lat(D); q = np.asarray(q, float); zero = not np.any(q); N = L ** D; nt = len(es); I = np.eye(S['n'])
    G = [X.gf(D, e) for e in es]; Gs = {(a, b): X.gf(D, np.array(es[a]) + np.array(es[b])) for a, b in X.pairs(nt) if a != b}
    con = np.zeros((nt, nt), complex); pr = np.zeros((nt, nt), complex)
    for lo in range(0, N, CHUNK):
        p = X.pgrid(L, D, lo, min(N, lo + CHUNK)); c2 = {}; fo = []
        for a in range(nt):
            S0, f, Spp = pieces(rule, D, p, q, *G[a], zero); fo.append(f)
            if a == 0: Gp = (m * I - (S0 - X.adj(S0))) / (Ehat2(rule, p) + m * m)[:, None, None]
            c2[(a, a)] = -X.tr2(Gp, Spp - X.adj(Spp))
        for (a, b), Gab in Gs.items():
            Spp = pieces(rule, D, p, q, *Gab, zero)[2]; c2[(a, b)] = 0.5 * (-X.tr2(Gp, Spp - X.adj(Spp)) - c2[(a, a)] - c2[(b, b)])
        for (a, b), v in c2.items():
            con[a, b] += v
            if a != b: con[b, a] += v
        for t in fo[0]:
            pt, rt = fo[0][t][2], fo[0][t][3]; dt = X.dmat(S, pt); S0t = rt[:, :, None] * dt / rt[:, None, :]
            Gt = (m * I - (S0t - X.adj(S0t))) / (Ehat2(rule, pt) + m * m)[:, None, None]
            Dp = [fo[a][t][0] - X.adj(fo[a][t][1]) for a in range(nt)]; Db = [fo[a][t][1] - X.adj(fo[a][t][0]) for a in range(nt)]
            GD = [Gt @ x for x in Dp]; GB = [Gp @ x for x in Db]
            for a, b in X.pairs(nt):
                v = 0.5 * (X.tr2(GB[a], GD[b]) + X.tr2(GB[b], GD[a]))
                pr[a, b] += v
                if a != b: pr[b, a] += v
    sd = N if zero else N / 2; tot = con + pr
    return dict(Pi=(tot.real / sd).tolist(), contact=(con.real / sd).tolist(), pair=(pr.real / sd).tolist(), imag=float(np.abs(tot.imag).max() / sd))


def exact_uniform(rule, D, m, L, g):
    """Exact energy (D = 3) or W (D = 4) for a uniform metric g: exact M (rule) and exact square roots."""
    S = X.lat(D); N = L ** D; tot = 0.0; G = X.gexact(S, g)
    for lo in range(0, N, CHUNK):
        p = X.pgrid(L, D, lo, min(N, lo + CHUNK)); d = X.dmat(S, p); B = Bgen(rule, D, p, np.zeros(D), G)
        w, V = np.linalg.eigh(B); Mh = V @ (np.sqrt(w)[:, :, None] * X.adj(V)); Mmh = V @ ((1 / np.sqrt(w))[:, :, None] * X.adj(V))
        Sg = Mh @ d @ Mmh
        if D == 3:
            ev = np.linalg.eigvalsh(Sg + X.adj(Sg) + m * S['Gam']); tot += ev[ev < 0].sum()
        else:
            tot += -np.linalg.slogdet(Sg - X.adj(Sg) + m * np.eye(S['n']))[1].sum()
    return tot


# ---------------- Part A driver: small-q W, pole tracking ----------------
DIRA = ('100', '110', '111')


def pole(Pren, g, Dl):
    """Real subthreshold zero of D_R(s) = Pren - 2 sum g s/(Delta(Delta^2 - s)), its residue Z = [-dD_R/ds]^-1, and any
    imaginary-axis (growing) root."""
    gap2 = float(Dl.min()) ** 2; DR = lambda s: Pren - 2 * (g * s / (Dl * (Dl ** 2 - s))).sum()
    out = dict(gap=float(np.sqrt(gap2)), omega=None, Z=None, growth=None)
    if Pren > 0 and DR(gap2 * (1 - 1e-12)) < 0:
        s0 = brentq(DR, 0.0, gap2 * (1 - 1e-12), xtol=1e-16, rtol=1e-14); out['omega'] = float(np.sqrt(s0))
        out['Z'] = float(1 / (2 * (g * Dl / (Dl ** 2 - s0) ** 2).sum()))
    DRi = lambda y: Pren + 2 * (g * y * y / (Dl * (Dl ** 2 + y * y))).sum()
    if Pren < 0: out['growth'] = float(brentq(DRi, 1e-12, 1e3)) if DRi(1e3) > 0 else 'no sign change up to 1e3'
    return out


def jobA(args):
    m, Lp, dn, tk = args; t0 = time.process_time(); n = np.array(X.DIRS[dn], float); n /= np.linalg.norm(n)
    e = X.tolist(X.tt_basis(X.DIRS[dn], 3)[tk]); z = respH('W', m, Lp, np.zeros(3), e); res = {'0': z}
    for q in QA:
        r = respH('W', m, Lp, q * n, e, keep=True); g, Dl = r.pop('g'), r.pop('Delta')
        r['pole'] = pole(r['Pi'] - z['Pi'], g, Dl); res[f'{q:g}'] = r
    return dict(part='A', m=m, Lp=Lp, dir=dn, tensor=tk, res=res, cpu_s=time.process_time() - t0, meta=meta())


# ---------------- Part B driver: Euclidean 4D W (GC104 Part B protocol without [123]) ----------------
def jobB(args):
    m, L, kind, key, j = args; t0 = time.process_time()
    if kind == 'inv':
        q = np.zeros(4); q[3] = 2 * np.pi * j / L; r = respE('W', 4, m, L, q, [X.tolist(X.INV[key])])
    elif kind == 'lapse':
        q = X.qvec(L, (1, 0, 0), j, 4); r = respE('W', 4, m, L, q, [np.diag([-2.0, -2, -2, 2]).tolist()])
    else:
        Bt = X.tt_basis(X.DIRS[key], 4); q = X.qvec(L, X.DIRS[key], j, 4); r = respE('W', 4, m, L, q, [X.tolist(Bt['p']), X.tolist(Bt['x'])])
    if kind != 'sp': r = {k: (v[0][0] if isinstance(v, list) else v) for k, v in r.items()}
    return dict(part='B', m=m, L=L, kind=kind, key=key, j=j, q=q.tolist(), k2=float(q @ q), **r, cpu_s=time.process_time() - t0, meta=meta())


def name(r):
    return (f"A_m{r['m']:g}_Lp{r['Lp']}_{r['dir']}_{r['tensor']}" if r['part'] == 'A' else f"B_m{r['m']:g}_L{r['L']}_{r['kind']}_{r['key']}_j{r['j']}") + '.json'


def jobs():
    A = lambda m, Lps: [('A', (m, Lp, dn, tk)) for Lp in Lps for dn in DIRA for tk in ('p', 'x')]
    B = lambda L: [('B', (m, L, 'inv', k, j)) for m in MB for k in X.INV for j in JB] + [('B', (m, L, 'lapse', 'x', j)) for m in MB for j in JB] \
        + [('B', (m, L, 'sp', dn, j)) for m in MB for dn in ('110', '111') for j in (1, 2, 3)]
    return A(0.2, (64, 48)) + B(16) + A(0.5, (48,)) + B(12)          # priority order


def _nm(kind, a):
    return name(dict(part='A', m=a[0], Lp=a[1], dir=a[2], tensor=a[3]) if kind == 'A' else dict(part='B', m=a[0], L=a[1], kind=a[2], key=a[3], j=a[4]))


def _dispatch(ka):
    k, a = ka; return jobA(a) if k == 'A' else jobB(a)


def run(stop_h=1.8):
    REC = OUT / 'records'; REC.mkdir(parents=True, exist_ok=True)
    todo = [(k, a) for k, a in jobs() if not (REC / _nm(k, a)).exists()]; used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600
    print('todo', len(todo), 'used', used, flush=True)
    with Pool(int(os.environ.get('MODELG_WORKERS', 2))) as pool:
        for r in pool.imap(_dispatch, todo):
            (REC / name(r)).write_text(json.dumps(r) + '\n'); used += r['cpu_s'] / 3600
            print(name(r), 'cpu %.0f used %.3f' % (r['cpu_s'], used), flush=True)
            if used > stop_h: print('STOP: in-run cap reached', flush=True); pool.terminate(); break


# ---------------- checks (S1 a-c, e) ----------------
def checks():
    from scipy.linalg import expm
    out = {}; R5 = ROOT / 'results/EX-GC105/records'
    # (a) rule F reproduces GC105 Stage 1 (Bloch, off-grid q) and GC104 Part B (respB2)
    r = json.loads((R5 / 'S1_m0.2_Lp48_100_x.json').read_text()); e = X.tolist(X.tt_basis((1, 0, 0), 3)['x']); worst = 0.0
    for qq in ('0', '0.04'):
        o = respH('F', 0.2, 48, np.array([float(qq), 0, 0]), e)
        worst = max(worst, *(abs(o[k] / r['res'][qq][k] - 1) for k in ('contact', 'pair', 'kappa_t')))
    B = X.tt_basis((1, 1, 1), 4); es = [X.tolist(B['p']), X.tolist(B['x'])]; q = X.qvec(6, (1, 1, 1), 1, 4)
    out['a'] = dict(F_vs_GC105_stage1=worst, F4D_vs_GC104_respB2=float(np.abs(np.array(respE('F', 4, 0.5, 6, q, es)['Pi']) - np.array(X.respB2(0.5, 6, q, es)['Pi'])).max()))
    # (b) rule W reproduces GC105 Stage 2 (exact square roots, block route, L = 16)
    worst = 0.0
    for tk in ('p', 'x'):
        e = X.tolist(X.tt_basis((1, 0, 0), 3)[tk])
        for j in (0, 1, 2, 3):
            r = json.loads((R5 / f'S2_W_m0.5_{tk}_j{j}.json').read_text()); o = respH('W', 0.5, 16, np.array([2 * np.pi * j / 16, 0, 0]), e)
            worst = max(worst, *(abs(o[k] / r[k] - 1) for k in ('contact', 'pair', 'kappa_t')))
    out['b'] = dict(W_vs_GC105_stage2=worst)
    # (c) W uniform perturbative vs exact 5-point difference (exact M, exact square roots), D = 3 and 4
    c = {}; hh = 1e-3; m = 0.3
    for D, Lc in ((3, 6), (4, 4)):
        for nm, e in (('x', X.tt_basis((1, 1, 1), D)['x']), ('p', X.tt_basis((1, 0, 0), D)['p']), ('N', np.diag([-2.0, -2, -2, 2]) if D == 4 else None)):
            if e is None: continue
            Ev = {k: exact_uniform('W', D, m, Lc, expm(k * hh * e)) for k in (-2, -1, 0, 1, 2)}
            fd = (-Ev[2] + 16 * Ev[1] - 30 * Ev[0] + 16 * Ev[-1] - Ev[-2]) / (12 * hh ** 2) / Lc ** D
            pert = respH('W', m, Lc, np.zeros(3), X.tolist(e))['Pi'] if D == 3 else respE('W', 4, m, Lc, np.zeros(4), [X.tolist(e)])['Pi'][0][0]
            c[f'D{D}_{nm}'] = dict(fd=fd, pert=pert, rel=abs(fd / pert - 1))
    out['c'] = c
    # flat identities: H0^2 = (Ehat^2 + m^2) 1 (D = 3), (m + D0)(m - D0) = (Ehat^2 + m^2) 1 (D = 4)
    rng = np.random.default_rng(1); fl = {}
    for D in (3, 4):
        S = X.lat(D); p = rng.uniform(0, 2 * np.pi, (200, D)); S0 = pieces('W', D, p, np.zeros(D), *X.gf(D, np.eye(D) * 0 + np.diag([1.0] + [0] * (D - 1))), True)[0]
        A = S0 + X.adj(S0) if D == 3 else 1j * (S0 - X.adj(S0)); fl[f'D{D}'] = float(np.abs(A @ A - Ehat2('W', p)[:, None, None] * np.eye(S['n'])).max())
    out['flat_identity'] = fl
    # (e) t <-> x for [100] under W (D = 4, L = 6) and the invariant shortcut ([123], q along time)
    B = X.tt_basis((1, 0, 0), 4); es = [X.tolist(B['p']), X.tolist(B['x'])]; qt = np.zeros(4); qt[3] = 2 * np.pi / 6
    a = np.array(respE('W', 4, 0.5, 6, X.qvec(6, (1, 0, 0), 1, 4), es)['Pi']); b = np.array(respE('W', 4, 0.5, 6, qt, es)['Pi'])
    inv = {k: respE('W', 4, 0.5, 6, qt, [X.tolist(v)])['Pi'][0][0] for k, v in X.INV.items()}; B3 = X.tt_basis((1, 2, 3), 4)
    d = np.array(respE('W', 4, 0.5, 6, qt, [X.tolist(B3['p']), X.tolist(B3['x'])])['Pi'])
    out['e'] = dict(t_x=float(np.abs(a - b).max()), inv_shortcut=float(np.abs(d - np.array([[X.from_inv(inv, B3[u], B3[v]) for v in 'px'] for u in 'px'])).max()))
    # builder: rule F = GC104 Bop; rule W = GC105 per-cube entry table (D = 3)
    import exgc105 as W5
    p = rng.uniform(0, 2 * np.pi, (20, 3)); G = rng.normal(size=(8, 8)); G = G + G.T; t = np.zeros(3); M = np.zeros((20, 8, 8), complex)
    for a_, s, b_, s2, w in W5.entries('W'):
        if X.lat(3)['deg'][a_] == X.lat(3)['deg'][b_]: M[:, a_, b_] += G[a_, b_] * w * np.exp(1j * p @ (np.array(s2) - np.array(s)))
    fb = 0.0
    for D in (3, 4):
        pp = rng.uniform(0, 2 * np.pi, (20, D)); tt = rng.uniform(-1, 1, D); GG = rng.normal(size=(2 ** D, 2 ** D)); GG = GG + GG.T
        fb = max(fb, float(np.abs(Bgen('F', D, pp, tt, GG) - X.Bop(X.lat(D), pp, tt, GG)).max()))
    out['builder'] = dict(F_vs_Bop=fb, W_vs_GC105_entries=float(np.abs(Bgen('W', 3, p, t, G) - M).max()))
    return out


if __name__ == '__main__':
    a = sys.argv[1]
    if a == 'checks': (OUT.mkdir(parents=True, exist_ok=True), (OUT / 'checks.json').write_text(json.dumps(checks(), indent=1) + '\n'), print((OUT / 'checks.json').read_text()))
    elif a == 'run': run(float(sys.argv[2]) if len(sys.argv) > 2 else 1.8)
