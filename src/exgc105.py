"""EX-GC105 (exploratory): where does GC104's shear instability come from?
Stage 1: rule F (GC104's frozen Hodge rule), off-grid small q by Bloch sums on a dense p grid (Brillouin-zone integral),
         Pi_ren split into contact (second variation) and pair (first-variation vertices) parts.
Stage 2: rule F versus rule W (cubical Whitney / Galerkin mass matrix), axial [100], block route (real space along x,
         transverse Bloch momenta), exact M(eps) and exact square roots; A1, A2 from +-h differences of H(eps).
Plan: spec/EX-GC105_plan.md. Our construction; not LaViolette's Model G and not Chain Theory.
  python src/exgc105.py checks | dev | run
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import itertools, json, platform, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np, scipy
from scipy.linalg import expm
from scipy.optimize import brentq
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc104 as X
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC105'
MS = (0.2, 0.5); QS = (0.02, 0.04, 0.08); LPS = (48, 64); LB = 16; HH = 1e-3
S3D = X.lat(3); TAUS = S3D['taus']; DEG = S3D['deg']; GAM = np.diag(S3D['Gam'])


def meta():
    return dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)


# ---------------- Stage 1: rule F, contact / pair split at arbitrary q ----------------
def parts(m, Lp, q, e):
    """Return contact, pair (Pi = contact + pair) and kappa_t for a single tensor at wavevector q (rule F)."""
    S = S3D; q = np.asarray(q, float); zero = not np.any(q); N = Lp ** 3; I8 = np.eye(8); G1, G2 = X.gf(3, e)
    A2 = st = kt = 0.0
    for lo in range(0, N, X.CHUNK):
        p = X.pgrid(Lp, 3, lo, min(N, lo + X.CHUNK)); d0 = X.dmat(S, p)
        H0 = d0 + X.adj(d0) + m * S['Gam']; E0 = np.sqrt(X.phat2(p) + m * m); Pm = 0.5 * (I8 - H0 / E0[:, None, None])
        Spp = X.second(S, p, q, G1, G2, zero); A2 += np.real(X.tr2(Pm, Spp + X.adj(Spp)))
        _, fo = X.first(S, p, q, G1, zero)
        for t, (S1, Sb, Bt, Bb, dt) in fo.items():
            H1 = S1 + X.adj(Sb); H0t = dt + X.adj(dt) + m * S['Gam']; Et = np.sqrt(X.phat2(p + np.array(t)) + m * m)
            Pp = 0.5 * (I8 + H0t / Et[:, None, None]); g = np.real(((Pp @ H1 @ Pm) * np.conj(H1)).sum((1, 2))); Dl = E0 + Et
            st += -2 * (g / Dl).sum(); kt += 2 * (g / Dl ** 3).sum()
    sd = N if zero else N / 2
    return dict(contact=A2 / sd, pair=st / sd, Pi=(A2 + st) / sd, kappa_t=kt / sd)


def job1(args):
    m, Lp, dn, tk = args; t0 = time.process_time(); n = np.array(X.DIRS[dn], float); n /= np.linalg.norm(n)
    e = X.tolist(X.tt_basis(X.DIRS[dn], 3)[tk]); res = {f'{q:g}': parts(m, Lp, q * n, e) for q in (0.0,) + QS}
    return dict(stage=1, m=m, Lp=Lp, dir=dn, tensor=tk, res=res, cpu_s=time.process_time() - t0, meta=meta())


# ---------------- Stage 2: block route, rules F and W ----------------
def entries(rule):
    """Per-cube mass-matrix entries: (a, s, b, s2, weight); weight multiplies G^ab(g_cube)."""
    out = []
    for a in range(8):
        k = DEG[a]; Ia = set(S3D['orient'][a])
        for b in range(8):
            if DEG[b] != k: continue
            Ib = set(S3D['orient'][b])
            for s in S3D['cells'][a]:
                for s2 in S3D['cells'][b]:
                    if rule == 'F':
                        if a == b and np.array_equal(s, s2): w = 1.0 / 2 ** (3 - k)
                        elif a != b: w = 1.0 / 4 ** (3 - k)
                        else: continue
                    else:
                        w = 1.0
                        for i in range(3):
                            if i not in Ia and i not in Ib: w *= 1 / 3 if s[i] == s2[i] else 1 / 6
                            elif (i in Ia) != (i in Ib): w *= 0.5
                    out.append((a, tuple(s), b, tuple(s2), w))
    return out


class Block:
    def __init__(self, rule, L):
        self.L = L; E = entries(rule); n = 8 * L; ys = np.arange(L)
        self.rows = np.concatenate([8 * ((ys + s[0]) % L) + a for a, s, b, s2, w in E])
        self.cols = np.concatenate([8 * ((ys + s2[0]) % L) + b for a, s, b, s2, w in E])
        self.ab = np.concatenate([np.full(L, 8 * a + b) for a, s, b, s2, w in E]); self.yx = np.tile(ys, len(E))
        self.w = np.concatenate([np.full(L, w) for a, s, b, s2, w in E])
        self.dperp = np.concatenate([np.tile(np.array(s2[1:]) - np.array(s[1:]), (L, 1)) for a, s, b, s2, w in E])
        self.n = n

    def M(self, Gs, kp):
        """Gs: (L, 8, 8) form metrics per cube; kp = (ky, kz)."""
        val = Gs.reshape(self.L, 64)[self.yx, self.ab] * self.w * np.exp(1j * self.dperp @ np.asarray(kp))
        M = np.zeros((self.n, self.n), complex); np.add.at(M, (self.rows, self.cols), val); return M


def dblock(L, kp):
    n = 8 * L; d = np.zeros((n, n), complex)
    for x in range(L):
        for u, l, i, s in S3D['ups']:
            if i == 0: d[8 * x + u, 8 * ((x + 1) % L) + l] += s; d[8 * x + u, 8 * x + l] -= s
            else: d[8 * x + u, 8 * x + l] += s * (np.exp(1j * kp[i - 1]) - 1)
    return d


def Hblock(blk, d, Gs, kp, m):
    M = blk.M(Gs, kp); w, V = np.linalg.eigh(M)
    if w.min() <= 0: raise ValueError('M not positive definite')
    Sg = (V * np.sqrt(w)) @ V.conj().T @ d @ (V / np.sqrt(w)) @ V.conj().T
    return Sg + Sg.conj().T + np.diag(np.tile(m * GAM, blk.L)), w.min()


def job2(args):
    rule, m, tk, j = args; t0 = time.process_time(); L = LB; blk = Block(rule, L); e = np.asarray(X.tt_basis((1, 0, 0), 3)[tk])
    c = np.cos(2 * np.pi * j * (np.arange(L) + 0.5) / L); sd = L ** 3 / (2 if j else 1)
    Gs = {k: np.array([X.gexact(S3D, expm(k * HH * cc * e)) for cc in c]) for k in (-2, -1, 0, 1, 2)}
    con = pair = kt = 0.0; Et = {k: 0.0 for k in Gs}; gs, Ds = [], []; mineig = np.inf
    ks = 2 * np.pi * np.arange(L) / L
    for kp in itertools.product(ks, repeat=2):
        d = dblock(L, kp); H = {}
        for k in Gs:
            H[k], mn = Hblock(blk, d, Gs[k], kp, m); mineig = min(mineig, mn)
            ev = np.linalg.eigvalsh(H[k]); Et[k] += ev[ev < 0].sum()
        A1 = (-H[2] + 8 * H[1] - 8 * H[-1] + H[-2]) / (12 * HH); A2 = (-H[2] + 16 * H[1] - 30 * H[0] + 16 * H[-1] - H[-2]) / (12 * HH ** 2)
        ev, V = np.linalg.eigh(H[0]); oc, em = ev < 0, ev > 0
        a1 = V.conj().T @ A1 @ V; a2 = np.real(np.diag(V.conj().T @ A2 @ V))
        g = np.abs(a1[np.ix_(oc, em)]) ** 2; Dl = ev[em][None, :] - ev[oc][:, None]
        con += a2[oc].sum(); pair += -2 * (g / Dl).sum(); kt += 2 * (g / Dl ** 3).sum()
        if j == 1: gs.append(g.ravel()); Ds.append(Dl.ravel())
    fd5 = (-Et[2] + 16 * Et[1] - 30 * Et[0] + 16 * Et[-1] - Et[-2]) / (12 * HH ** 2)
    out = dict(stage=2, rule=rule, m=m, tensor=tk, j=j, contact=con / sd, pair=pair / sd, Pi=(con + pair) / sd, Pi_fd5=fd5 / sd,
               kappa_t=kt / sd, min_M_eig=float(mineig))
    if j == 1:
        g = np.concatenate(gs) / sd; Dl = np.concatenate(Ds); keep = g > 1e-14 * g.max(); u, inv = np.unique(np.round(Dl[keep], 10), return_inverse=True)
        out['pole'] = dict(Delta=(np.bincount(inv, weights=Dl[keep]) / np.bincount(inv)).tolist(), g=np.bincount(inv, weights=g[keep]).tolist())
    out.update(cpu_s=time.process_time() - t0, meta=meta()); return out


# ---------------- S4: flat dispersion ----------------
def flat_bands(rule, nvec, ps):
    """Lowest positive massless band of the flat Bloch operator along unit direction nvec at |p| in ps."""
    E = entries(rule); n = np.array(nvec, float); n /= np.linalg.norm(n); out = []
    for pm in ps:
        p = pm * n; M = np.zeros((8, 8), complex)
        for a, s, b, s2, w in E:
            if a == b: M[a, b] += w * np.exp(1j * p @ (np.array(s2) - np.array(s)))     # flat G^ab = delta_ab
        d = X.dmat(S3D, p[None])[0]; w_, V = np.linalg.eigh(M); Mh = (V * np.sqrt(w_)) @ V.conj().T; Mmh = (V / np.sqrt(w_)) @ V.conj().T
        Sg = Mh @ d @ Mmh; ev = np.linalg.eigvalsh(Sg + Sg.conj().T); out.append(float(ev[ev > 1e-12].min()))
    return out


def checks():
    """S1(c): W positive definite and M_W(p = 0) = 1 (flat); S1(a) dev comparison is done in dev()."""
    out = {}
    for rule in ('F', 'W'):
        E = entries(rule); worst = 0.0; minev = np.inf
        for p in [np.zeros(3), np.array([0.3, -1.1, 2.0]), np.array([np.pi, np.pi, np.pi])]:
            M = np.zeros((8, 8), complex)
            for a, s, b, s2, w in E:
                if a == b: M[a, b] += w * np.exp(1j * p @ (np.array(s2) - np.array(s)))
            minev = min(minev, np.linalg.eigvalsh(M).min())
            if not p.any(): worst = float(np.abs(M - np.eye(8)).max())
        out[rule] = dict(flat_M_p0_minus_1=worst, flat_min_eig=float(minev))
    blk = Block('W', 4); Gs = np.array([X.gexact(S3D, expm(0.3 * np.cos(np.pi * (y + 0.5) / 2) * np.asarray(X.tt_basis((1, 1, 0), 3)['x']))) for y in range(4)])
    out['W_curved_min_eig'] = float(np.linalg.eigvalsh(blk.M(Gs, (0.7, -1.2))).min())
    return out


def dev():
    t0 = time.process_time(); print(json.dumps(checks(), indent=1))
    for rule in ('F', 'W'):
        print(rule, 'band [100]', np.round(np.array(flat_bands(rule, (1, 0, 0), (0.05, 0.1, 0.2))) / np.array((0.05, 0.1, 0.2)), 5),
              '[111]', np.round(np.array(flat_bands(rule, (1, 1, 1), (0.05, 0.1, 0.2))) / np.array((0.05, 0.1, 0.2)), 5))
    for rule in ('F', 'W'):
        for tk in ('p', 'x'):
            r = job2((rule, 0.5, tk, 1)); print(rule, tk, {k: (round(v, 8) if isinstance(v, float) else '') for k, v in r.items() if k in ('contact', 'pair', 'Pi', 'Pi_fd5', 'kappa_t', 'min_M_eig', 'cpu_s')}, flush=True)
    print('cpu', time.process_time() - t0)


if __name__ == '__main__':
    {'checks': lambda: print(json.dumps(checks(), indent=1)), 'dev': dev}[sys.argv[1]]()


def name(r):
    return (f"S1_m{r['m']:g}_Lp{r['Lp']}_{r['dir']}_{r['tensor']}" if r['stage'] == 1 else f"S2_{r['rule']}_m{r['m']:g}_{r['tensor']}_j{r['j']}") + '.json'


def run(stop_h=0.9):
    REC = OUT / 'records'; REC.mkdir(parents=True, exist_ok=True)
    J2 = [('S2', (rule, m, tk, j)) for rule in ('F', 'W') for m in MS for tk in ('p', 'x') for j in range(4)]
    J1 = [('S1', (m, Lp, dn, tk)) for Lp in LPS[::-1] for m in MS for dn in ('100', '111') for tk in ('p', 'x')]
    nm = lambda kind, a: name(dict(stage=2, rule=a[0], m=a[1], tensor=a[2], j=a[3]) if kind == 'S2' else dict(stage=1, m=a[0], Lp=a[1], dir=a[2], tensor=a[3]))
    todo = [(k, a) for k, a in J2 + J1 if not (REC / nm(k, a)).exists()]; used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600
    (OUT / 'flat_bands.json').write_text(json.dumps({rule: {dn: dict(p=[0.05, 0.1, 0.2], E=flat_bands(rule, X.DIRS[dn], (0.05, 0.1, 0.2))) for dn in ('100', '111')} for rule in ('F', 'W')}, indent=1) + '\n')
    print('todo', len(todo), 'used', used, flush=True)
    with Pool(int(os.environ.get('MODELG_WORKERS', 2))) as pool:
        for r in pool.imap_unordered(_dispatch, todo):
            (REC / name(r)).write_text(json.dumps(r) + '\n'); used += r['cpu_s'] / 3600
            print(name(r), 'cpu %.0f used %.3f' % (r['cpu_s'], used), flush=True)
            if used > stop_h: print('STOP: in-run cap reached', flush=True); pool.terminate(); break


def _dispatch(ka):
    k, a = ka; return job2(a) if k == 'S2' else job1(a)


if __name__ == '__main__' and sys.argv[1] == 'run':
    run()
