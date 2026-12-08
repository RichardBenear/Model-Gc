"""EX-GC127 Stage 2 (exploratory): exact (nonlinear) counted Dirac-Kahler vacuum for a planar, cube-constant metric g_c
(c = cube index along z = dimension 0; dimensions 1, 2 transverse space, 3 time). Transverse momenta are Bloch (uniform
grid), z is real space (periodic). Whitney mass matrix M assembled cube by cube with exact Hodge factors G^ab(g_c)
(exgc104.gexact) and the 1D Whitney weights of exgc106.Bgen; S = M^1/2 d M^-1/2; W = -sum log|det(S - S^+ + m)| (GC106/108
conventions, Hodge coupling, no V_R spinor term). Pure-gauge test: shear y -> y + s(z), metric (1 + f^2, f; f, 1) in
(z, y), det 1, flat for any f(z); physical control: TT wave exp(f sigma_xy). Plan: spec/EX-GC127_stage2_plan.md.
CVM, our construction.
  python src/exgc127s2.py gates | run [stop_h]
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import itertools, json, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc104 as X, exgc106 as Y, exgc108 as Z
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC127/stage2'
S4 = X.lat(4); NC = S4['n']; TY = Y.types(4, 'W')
MU = 0.1; SPEC_C = ((1.0, +1), (2.0, +1), (3.0, +1), (np.sqrt(7 / 3), -2), (np.sqrt(28 / 3), -1))   # GC113 spectrum C
FL = [(f * MU, w) for f, w in SPEC_C]
ZW = {0: {(0, 0): 1.0}, 1: {(0, 0): .5, (1, 0): .5}, 2: {(0, 0): .5, (0, 1): .5},
      3: {(0, 0): 1 / 3, (1, 1): 1 / 3, (0, 1): 1 / 6, (1, 0): 1 / 6}}            # (s_a, s_b) weights per 1D Whitney type


def tfac(k):
    """(6, 3) zero-transfer transverse 1D factors for momentum k (dims 1..3), indexed by type."""
    ea, eb = np.exp(-1j * k), np.exp(1j * k)
    return np.stack([np.ones(3, complex), (1 + ea) / 2, (1 + eb) / 2, (2 + np.cos(k)) / 3 + 0j, (1 + 0 * ea) + 0j, (1 + ea) * (1 + eb) / 4])


def build(k, Gs):
    """Dense M (Hermitian) and d for transverse momentum k (3,) and per-cube Hodge factors Gs (Lz, 16, 16)."""
    Lz = len(Gs); n = NC * Lz; M = np.zeros((n, n), complex); d = np.zeros((n, n), complex); F = tfac(k)
    Ft = np.ones((NC, NC), complex)
    for i in range(1, 4): Ft *= F[np.where(TY[:, :, i] < 0, 0, TY[:, :, i]), i - 1]
    for c in range(Lz):
        G = Gs[c]
        for a in range(NC):
            for b in range(NC):
                if TY[a, b, 0] < 0 or G[a, b] == 0: continue
                for (sa, sb), wz in ZW[TY[a, b, 0]].items():
                    M[((c + sa) % Lz) * NC + a, ((c + sb) % Lz) * NC + b] += G[a, b] * wz * Ft[a, b]
    for z in range(Lz):
        for u, l, i, s in S4['ups']:
            if i == 0:
                d[z * NC + u, ((z + 1) % Lz) * NC + l] += s; d[z * NC + u, z * NC + l] -= s
            else:
                d[z * NC + u, z * NC + l] += s * (np.exp(1j * k[i - 1]) - 1)
    return M, d


def W_planar(gs, Lt, flav=None, ks=None):
    """Per-flavour W (sum over k) for cube metrics gs (Lz, 4, 4); returns array over flav."""
    flav = FL if flav is None else flav; Gs = np.array([X.gexact(S4, g) for g in gs]); n = NC * len(gs)
    if ks is None: ks = [np.array(t) * 2 * np.pi / Lt for t in itertools.product(range(Lt), repeat=3)]
    out = np.zeros(len(flav)); I = np.eye(n)
    for k in ks:
        M, d = build(k, Gs); w, V = np.linalg.eigh(M)
        Sg = (V * np.sqrt(w)) @ (V.conj().T @ d @ V) @ (V.conj().T / np.sqrt(w)[:, None])
        A = Sg - Sg.conj().T
        for j, (m, _) in enumerate(flav): out[j] += -np.linalg.slogdet(A + m * I)[1]
    return out


def W_uniform(g, Lz, Lt, flav=None):
    """Same box (Lz x Lt^3), constant metric g, Bloch in all four directions (exgc106.exact_uniform formula)."""
    flav = FL if flav is None else flav; G = X.gexact(S4, g)
    p = np.array([[2 * np.pi * a / Lz, 2 * np.pi * b / Lt, 2 * np.pi * c / Lt, 2 * np.pi * e / Lt]
                  for a in range(Lz) for b in range(Lt) for c in range(Lt) for e in range(Lt)])
    dd = X.dmat(S4, p); B = Y.Bgen('W', 4, p, np.zeros(4), G); w, V = np.linalg.eigh(B)
    Mh = V @ (np.sqrt(w)[:, :, None] * X.adj(V)); Mmh = V @ ((1 / np.sqrt(w))[:, :, None] * X.adj(V)); Sg = Mh @ dd @ Mmh
    return np.array([-np.linalg.slogdet(Sg - X.adj(Sg) + m * np.eye(NC))[1].sum() for m, _ in flav])


def gauge_g(f):
    g = np.eye(4); g[0, 0] = 1 + f * f; g[0, 1] = g[1, 0] = f; return g


def tt_g(f):
    g = np.eye(4); g[1, 1] = g[2, 2] = np.cosh(f); g[1, 2] = g[2, 1] = np.sinh(f); return g      # exp(f sigma_12)


def profile(A, Lz):
    return A * np.sin(2 * np.pi * (np.arange(Lz) + 0.5) / Lz)                                    # cube centres, zero mean


def gates():
    out = {}; t0 = time.process_time()
    # V1: constant metric, planar engine = Bloch formula (two metrics, small box)
    rng = np.random.default_rng(1); R = rng.normal(size=(4, 4)) * 0.2; g1 = np.eye(4) + R @ R.T * 0 + (R + R.T) / 2
    g1 = g1 @ g1.T / np.linalg.det(g1 @ g1.T) ** 0.25                                          # det 1, generic
    v = []
    for g in (gauge_g(0.4), g1):
        a = W_planar([g] * 6, 4); b = W_uniform(g, 6, 4); v.append(float(np.abs(a - b).max() / np.abs(b).max()))
    out['V1_rel'] = v; out['V1_pass'] = max(v) <= 1e-12
    # V2: small-amplitude TT cosine profile: second difference vs exgc108.respEw (rule W, uniform grid a = 0), L = 8
    L = 8; m = 0.5; q = 2 * np.pi / L; eps = 2e-3; e = np.zeros((4, 4)); e[1, 2] = e[2, 1] = 1.0
    prof = lambda s: [X.np.eye(4) if False else _expm(s * np.cos(q * (c + 0.5)) * e) for c in range(L)]
    fl = [(m, 1)]; Wp = W_planar(prof(eps), L, fl)[0]; Wm = W_planar(prof(-eps), L, fl)[0]; W0 = W_planar(prof(0.0), L, fl)[0]
    fd = (Wp + Wm - 2 * W0) / eps ** 2 / (L ** 4 / 2)
    ref = Z.respEw('W', m, L, [q, 0, 0, 0], e, a=0.0)['Pi']
    out['V2'] = dict(fd=fd, respEw=ref, rel=abs(fd / ref - 1) if ref else None, rel_neg=abs(fd / -ref - 1) if ref else None)
    out['V2_pass'] = bool(min(out['V2']['rel'], out['V2']['rel_neg']) <= 1e-4)
    out['cpu_s'] = time.process_time() - t0; out['meta'] = Z.meta()
    return out


def _expm(h):
    w, V = np.linalg.eigh(h); return (V * np.exp(w)) @ V.T


if __name__ == '__main__':
    if sys.argv[1] == 'gates':
        OUT.mkdir(parents=True, exist_ok=True); r = gates(); print(json.dumps(r, indent=1, default=float))
        (OUT / 'gates.json').write_text(json.dumps(r, indent=1, default=float))


# ---------------- production ----------------
LT = 12; LZS = (16, 24); AMPS = (0.05, 0.1, 0.2, 0.3, 0.5); KINDS = dict(gauge=gauge_g, tt=tt_g)


def jobs():
    J = []
    for Lz in LZS:
        J.append(('cfg', Lz, 'flat', 0.0))
        for kind in KINDS:
            J += [('cfg', Lz, kind, A) for A in AMPS]
            fs = sorted({round(abs(float(f)), 12) for A in AMPS for f in profile(A, Lz)})
            J += [('uni', Lz, kind, f) for f in fs]
    J.append(('uni', 16, 'flat', 0.0)); J.append(('uni', 24, 'flat', 0.0))
    return sorted(J, key=lambda j: (j[0] != 'cfg', -j[1]))            # long jobs first


def name(j): return f"{j[0]}_Lz{j[1]}_{j[2]}_A{j[3]:.12f}.json"


def job(j):
    kind, Lz, lab, A = j; t0 = time.process_time(); mk = KINDS.get(lab, lambda f: np.eye(4))
    if kind == 'cfg': W = W_planar([mk(f) for f in profile(A, Lz)], LT)
    else: W = W_uniform(mk(A), Lz, LT)
    return dict(kind=kind, Lz=Lz, Lt=LT, label=lab, A=A, masses=[m for m, _ in FL], weights=[w for _, w in FL],
                W=W.tolist(), cpu_s=time.process_time() - t0, meta=Z.meta())


def run(stop_h=1.9):
    REC = OUT / 'records'; REC.mkdir(parents=True, exist_ok=True); J = jobs(); todo = [j for j in J if not (REC / name(j)).exists()]
    used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600
    used += json.loads((OUT / 'gates.json').read_text())['cpu_s'] / 3600 if (OUT / 'gates.json').exists() else 0
    print('todo', len(todo), 'used', used, flush=True)
    with Pool(int(os.environ.get('MODELG_WORKERS', 4))) as pool:
        for res in pool.imap_unordered(job, todo):
            j = (res['kind'], res['Lz'], res['label'], res['A']); (REC / name(j)).write_text(json.dumps(res) + '\n')
            used += res['cpu_s'] / 3600; print(name(j), 'cpu %.0f used %.3f' % (res['cpu_s'], used), flush=True)
            if used > stop_h: print('STOP: in-run cap reached', flush=True); pool.terminate(); break


if __name__ == '__main__' and sys.argv[1] == 'run':
    run(float(sys.argv[2]) if len(sys.argv) > 2 else 1.9)
