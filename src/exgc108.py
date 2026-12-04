"""EX-GC108 (exploratory): a boson-fermion counted vacuum (supertrace-balanced) in the Euclidean 4D Whitney sea.
Flavours: Dirac-Kahler fermion seas (weight +1 each, W_F = -ln det(D_g + m) = -1/2 ln det(Delta_g + m^2)) and real
bosonic form multiplets on the same cells (action phi (Delta_g + M^2) phi, Delta_g = -D_g^2 = S S^+ + S^+ S;
W_B = +1/2 ln det(Delta_g + M^2) = -W_F(M), weight -1 each). Every flavour's response comes from the GC106 engine
(rule W); the combination is linear. Spectrum family (scale mu): fermions mu and 3 mu, one complex boson (two real) at
sqrt(5) mu: STr 1 = 0, STr M^2 = 0. Internal Brillouin-zone sums use a periodic mapped grid p = u - a sin u per axis
(weight 1 - a cos u) that concentrates points near p = 0, where small masses need resolution.
Plan: spec/EX-GC108_plan.md. Our construction; not LaViolette's Model G and not Chain Theory.
  python src/exgc108.py checks | dev | run
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import json, platform, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np, scipy
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc104 as X, exgc106 as Y
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC108'
Q = 0.02; ALPHA = 0.8


def meta():
    return dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)


def mgrid(L, D, lo, hi, a):
    u = X.pgrid(L, D, lo, hi); return u - a * np.sin(u), np.prod(1 - a * np.cos(u), 1)


def respEw(rule, m, L, q, e, a=ALPHA, vertex=None):
    """GC106 respE (D = 4, one tensor) on the mapped grid; returns Pi, contact, pair (per site, sd as GC106)."""
    D = 4; S = X.lat(D); q = np.asarray(q, float); zero = not np.any(q); N = L ** D; I = np.eye(S['n']); G1, G2 = X.gf(D, e)
    old = Y.Bgen
    if vertex is not None: Y.Bgen = vertex
    con = pr = 0j
    try:
        for lo in range(0, N, Y.CHUNK):
            p, w = mgrid(L, D, lo, min(N, lo + Y.CHUNK), a)
            S0, fo, Spp = Y.pieces(rule, D, p, q, G1, G2, zero)
            Gp = w[:, None, None] * (m * I - (S0 - X.adj(S0))) / (Y.Ehat2(rule, p) + m * m)[:, None, None]
            con += -X.tr2(Gp, Spp - X.adj(Spp))
            for t, (S1, Sb, pt, rt) in fo.items():
                dt = X.dmat(S, pt); S0t = rt[:, :, None] * dt / rt[:, None, :]
                Gt = (m * I - (S0t - X.adj(S0t))) / (Y.Ehat2(rule, pt) + m * m)[:, None, None]
                pr += 0.5 * 2 * X.tr2(Gp @ (Sb - X.adj(S1)), Gt @ (S1 - X.adj(Sb)))
    finally:
        Y.Bgen = old
    sd = N if zero else N / 2
    return dict(Pi=float((con + pr).real / sd), contact=float(con.real / sd), pair=float(pr.real / sd), imag=float(abs((con + pr).imag) / sd))


# ---------------- spectrum and jobs ----------------
MUS = (0.4, 0.2, 0.1)
FLAV = ((1.0, +1), (3.0, +1), (np.sqrt(5.0), -2))          # (mass / mu, weight): fermions mu, 3 mu; complex boson sqrt5 mu
LAPSE = np.diag([-2.0, -2, -2, 2])
SPATIAL = (('111', 'x'), ('110', 'p'), ('110', 'x'))
SMOOTH_SP = (('111', 'x'), ('110', 'x'))


def smooth_vertex():
    import exgc106_varying_metric_pilot as P
    return P.cell_builder(Y, True)


def job(args):
    """One flavour mass m, grid L, mapping a: every response the scorer combines (per flavour)."""
    m, L, a, smooth = args; t0 = time.process_time(); out = {}
    tq = np.array([0, 0, 0, Q]); vx = smooth_vertex() if smooth else None
    out['uni'] = {k: respEw('W', m, L, np.zeros(4), v, a) for k, v in X.INV.items()}
    out['tim'] = {k: respEw('W', m, L, tq, v, a) for k, v in X.INV.items()}
    sp = {}
    for dn, tk in SPATIAL:
        n = np.array(X.DIRS[dn], float); n /= np.linalg.norm(n); sp[f'{dn}_{tk}'] = respEw('W', m, L, [*(Q * n), 0], X.tt_basis(X.DIRS[dn], 4)[tk], a)
    out['spa'] = sp
    out['lapse'] = dict(uni=respEw('W', m, L, np.zeros(4), LAPSE, a), x=respEw('W', m, L, [Q, 0, 0, 0], LAPSE, a))
    if smooth:
        out['s_tim'] = {k: respEw('W', m, L, tq, v, a, vx) for k, v in X.INV.items()}
        out['s_spa'] = {}
        for dn, tk in SMOOTH_SP:
            n = np.array(X.DIRS[dn], float); n /= np.linalg.norm(n); out['s_spa'][f'{dn}_{tk}'] = respEw('W', m, L, [*(Q * n), 0], X.tt_basis(X.DIRS[dn], 4)[tk], a, vx)
    return dict(m=m, L=L, a=a, smooth=smooth, q=Q, **out, cpu_s=time.process_time() - t0, meta=meta())


def name(r):
    return f"m{r['m']:.6f}_L{r['L']}_a{r['a']:g}{'_s' if r['smooth'] else ''}.json"


def jobs():
    J = [(f * mu, 16, ALPHA, True) for mu in MUS for f, _ in FLAV]                       # main
    J += [(f * mu, 12, ALPHA, False) for mu in MUS for f, _ in FLAV]                     # grid check (all mu)
    J += [(f * mu, 20, ALPHA, False) for mu in (0.1,) for f, _ in FLAV]                  # grid check (smallest mu)
    return J


def run(stop_h=2.7):
    REC = OUT / 'records'; REC.mkdir(parents=True, exist_ok=True)
    todo = [a for a in jobs() if not (REC / name(dict(m=a[0], L=a[1], a=a[2], smooth=a[3]))).exists()]
    todo.sort(key=lambda a: -a[1] ** 4 * (2 if a[3] else 1))
    used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600; print('todo', len(todo), 'used', used, flush=True)
    with Pool(int(os.environ.get('MODELG_WORKERS', 2))) as pool:
        for r in pool.imap_unordered(job, todo):
            (REC / name(r)).write_text(json.dumps(r) + '\n'); used += r['cpu_s'] / 3600
            print(name(r), 'cpu %.0f used %.3f' % (r['cpu_s'], used), flush=True)
            if used > stop_h: print('STOP: in-run cap reached', flush=True); pool.terminate(); break


# ---------------- checks ----------------
def checks():
    from scipy.linalg import expm
    out = {}
    e = X.tt_basis((1, 1, 1), 4)['x']; q = np.array([1, 1, 1, 0]) * Q / np.sqrt(3)
    r = Y.respE('W', 4, 0.5, 12, q, [X.tolist(e)]); z = respEw('W', 0.5, 12, q, e, a=0.0)
    out['a_unmapped_vs_GC106'] = abs(z['Pi'] / r['Pi'][0][0] - 1)
    # (b) boson identity: -ln det(D_g + M) = -1/2 ln det(Delta_g + M^2), Delta_g = -D_g^2, curved uniform metric, L = 4
    S = X.lat(4); g = expm(0.3 * X.tt_basis((1, 2, 0), 4)['p'] + 0.2 * LAPSE / 4); G = X.gexact(S, g); worst = 0.0
    p = X.pgrid(4, 4, 0, 256); d = X.dmat(S, p); B = Y.Bgen('W', 4, p, np.zeros(4), G)
    w, V = np.linalg.eigh(B); Sg = V @ (np.sqrt(w)[:, :, None] * X.adj(V)) @ d @ V @ ((1 / np.sqrt(w))[:, :, None] * X.adj(V)); Dg = Sg - X.adj(Sg)
    for M in (0.2, 1.3):
        a_ = np.linalg.slogdet(Dg + M * np.eye(16))[1].sum(); b_ = 0.5 * np.linalg.slogdet(-Dg @ Dg + M * M * np.eye(16))[1].sum(); worst = max(worst, abs(a_ / b_ - 1))
    out['b_boson_identity'] = worst
    # mapped-grid convergence of the supertrace-balanced uniform xy response (mu = 0.1), development values
    return out


if __name__ == '__main__':
    a = sys.argv[1]
    if a == 'checks': OUT.mkdir(parents=True, exist_ok=True); (OUT / 'checks.json').write_text(json.dumps(checks(), indent=1) + '\n'); print((OUT / 'checks.json').read_text())
    elif a == 'run': run(float(sys.argv[2]) if len(sys.argv) > 2 else 2.7)
    elif a == 'time':
        t = time.process_time(); r = job((0.2, 12, ALPHA, True)); print('L12 smooth job cpu', r['cpu_s'])
