"""EX-GC227 Stage A engine: ONE Dirac-Kahler fermion (no Wilson term) on the rebuilt 4D Poisson network of EX-GC202/203, shear ripple.
Plan: spec/EX-GC227_plan.md.  CVM, our construction.

Complex: the global Delaunay complex of the flat reference network (exgc147.Combi stars, deduplicated), fixed for the +-DL evaluations
(at amplitude DL no flip is expected; flips are counted through Geo's 'risky' flags).  Geometry: every simplex is the flat simplex with the
GEODESIC edge lengths of the rippled metric (Regge geometry).  Hodge stars: Whitney (Galerkin) mass matrices M_k from those lengths.
Weight ln det(D + m), D = d - delta:  sum_{k=0..3} S_k + const,  S_k = ln det(m^2 M_k + d_k^T M_{k+1} d_k) - ln det M_k - (r_{k-1} + h_k) ln m^2.
The k = 0 piece is a scalar with the same rule: F_scalar(Whitney) = -(S_0 + ln m^2)/2.
Paired on the same networks: the EX-GC203 scalar (Voronoi cells, exgc203.lnw) and the EX-GC202 Wilson fermion r = 1 (exact dense determinant).
python src/exgc227.py test | gate | run <stop core-h> <reserve per network core-h>"""
import os
os.environ.setdefault('GC202_DL', '3e-4')
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import itertools, json, math, platform, sys, time
from multiprocessing import Pool
import numpy as np, scipy.sparse as sp
from sksparse.cholmod import cho_factor
from exgc203 import B, DL, F, N, Path, Ripple, lnw, metric
import exgc203
OUT = Path(__file__).resolve().parents[1] / 'results/EX-GC227'; BOX = np.array([4., 4., 8., 4.]); MASS = 0.6; H_TORUS = (1, 4, 6, 4, 1)
CHS = ['tt1_uni', 'tt1_cos1', 'tt1_sin1', 'tt1_cos2', 'tt1_sin2']
exgc203.MASS = (MASS,)


# ---------------------------------------------------------------- complex
def complex_of(cb):
    """global 4-simplices from the vertex stars: each = 5 (id, offset) pairs, offsets relative to the lowest id.  Returns faces[k] = dict key -> index,
    top = list of keys, star_count (how many stars list each top simplex; 5 if consistent)."""
    seen = {}
    for row, i in zip(cb.simp, cb.simp_v):
        vs = [(int(i), (0, 0, 0, 0))] + [(int(cb.nb_j[a]), tuple(int(x) for x in cb.nb_o[a])) for a in row if a >= 0]
        if len(vs) != 5: continue
        vs.sort(); o0 = np.array(vs[0][1]); key = tuple((v, tuple(int(x) for x in np.array(o) - o0)) for v, o in vs)
        if len({v for v, _ in key}) != 5: raise RuntimeError('simplex with repeated vertex id (box too small)')
        seen[key] = seen.get(key, 0) + 1
    top = sorted(seen); faces = [{} for _ in range(5)]
    def canon(sub): o0 = np.array(sub[0][1]); return tuple((v, tuple(int(x) for x in np.array(o) - o0)) for v, o in sub)
    for t in top:
        for k in range(5):
            for c in itertools.combinations(range(5), k + 1): faces[k].setdefault(canon([t[a] for a in c]), len(faces[k]))
    return faces, top, np.array([seen[t] for t in top])


def incidence(faces):
    D = []
    for k in range(4):
        r, c, v = [], [], []
        for s, i in faces[k + 1].items():
            for j in range(k + 2):
                sub = s[:j] + s[j + 1:]; o0 = np.array(sub[0][1]); f = tuple((a, tuple(int(x) for x in np.array(o) - o0)) for a, o in sub)
                r.append(i); c.append(faces[k][f]); v.append((-1) ** j)
        D.append(sp.csr_matrix((v, (r, c)), shape=(len(faces[k + 1]), len(faces[k]))))
    return D


class Cx:
    """fixed combinatorics + index tables for vectorised Whitney matrices"""
    def __init__(self, cb):
        self.faces, self.top, self.count = complex_of(cb); self.D = incidence(self.faces); self.n = [len(f) for f in self.faces]
        E = sorted(self.faces[1], key=self.faces[1].get); self.ea = np.array([e[0][0] for e in E]); self.eb = np.array([e[1][0] for e in E]); self.eo = np.array([e[1][1] for e in E], float)
        T = len(self.top); self.tedge = np.zeros((T, 5, 5), np.int64); self.tface = []
        def canon(sub): o0 = np.array(sub[0][1]); return tuple((v, tuple(int(x) for x in np.array(o) - o0)) for v, o in sub)
        for t, key in enumerate(self.top):
            for a, b in itertools.combinations(range(5), 2): self.tedge[t, a, b] = self.tedge[t, b, a] = self.faces[1][canon([key[a], key[b]])]
        for k in range(5):
            subs = list(itertools.combinations(range(5), k + 1)); self.tface.append((subs, np.array([[self.faces[k][canon([key[a] for a in s])] for s in subs] for key in self.top])))
        self.terms = []
        for k in range(1, 4):                                   # (a, b, sign, rows of Gr, cols of Gr, s_i, u_j) for each Whitney term
            subs = self.tface[k][0]; L = []
            for a, s in enumerate(subs):
                for b, u in enumerate(subs):
                    for i in range(k + 1):
                        for j in range(k + 1): L.append((a, b, (-1) ** (i + j), [x for q, x in enumerate(s) if q != i], [x for q, x in enumerate(u) if q != j], s[i], u[j]))
            self.terms.append(L)


def lengths(cx, met, X, L):
    """geodesic length of every edge in metric met (points X, box L)"""
    GT = N.GammaTable(met, F._lz(L)); Es = met.E(X); xa = X[cx.ea]; xb = X[cx.eb] + L * cx.eo; v, res, ok = F._logmap3(GT, xa, xb, 24)
    if not ok.all(): raise RuntimeError('edge geodesic did not converge')
    return np.linalg.norm(np.einsum('nab,nb->na', Es[cx.ea], v), axis=1)


def whitney(cx, ell):
    """Whitney mass matrices M_0..M_4 (sparse) of the Regge geometry with edge lengths ell"""
    l2 = ell[cx.tedge] ** 2 * (1 - np.eye(5))[None]; G0 = (l2[:, 0, 1:, None] + l2[:, 0, None, 1:] - l2[:, 1:, 1:]) / 2; V = np.sqrt(np.linalg.det(G0)) / 24
    if not (V > 0).all(): raise RuntimeError('degenerate simplex')
    Gi = np.linalg.inv(G0); T = len(V); Gr = np.zeros((T, 5, 5)); Gr[:, 1:, 1:] = Gi; Gr[:, 0, 1:] = -Gi.sum(1); Gr[:, 1:, 0] = -Gi.sum(2); Gr[:, 0, 0] = Gi.sum((1, 2))
    M = []
    for k in range(5):
        subs, idx = cx.tface[k]; m = len(subs); blk = np.zeros((T, m, m))
        if k == 0: blk[:] = (np.ones((5, 5)) + np.eye(5))[None] / 30 * V[:, None, None]
        elif k == 4: blk[:, 0, 0] = 1 / V
        else:
            for a, b, sg, r, c, si, uj in cx.terms[k - 1]: blk[:, a, b] += sg * V * (1 + (si == uj)) / 30 * np.linalg.det(Gr[:, r][:, :, c])
            blk *= math.factorial(k) ** 2
        R = np.repeat(idx, m, axis=1).ravel(); C = np.tile(idx, (1, m)).ravel(); M.append(sp.csc_matrix((blk.ravel(), (R, C)), shape=(cx.n[k], cx.n[k])))
    return M, V


def dk(cx, M, m=MASS):
    """[S_0, S_1, S_2, S_3, ln det M_0..M_3]; ln det(D + m) = S_0 + S_1 + S_2 + S_3 + 8 ln m^2 on the 4-torus"""
    prev = 0; S = []; lm = []
    if not hasattr(cx, 'fac'): cx.fac = {}
    def logdet(key, A):
        A = A.tocsc(); A.sort_indices(); f = cx.fac.get(key)
        if f is not None and f[1] == A.nnz and np.array_equal(f[2], A.indptr) and np.array_equal(f[3], A.indices): f[0].factorize(A); return f[0].logdet()   # same pattern: reuse the ordering
        F_ = cho_factor(A); cx.fac[key] = (F_, A.nnz, A.indptr.copy(), A.indices.copy()); return F_.logdet()
    for k in range(4):
        l = logdet(('M', k), M[k]); S.append(logdet(('A', k), m * m * M[k] + cx.D[k].T @ M[k + 1] @ cx.D[k]) - l - (prev + H_TORUS[k]) * math.log(m * m)); lm.append(l)
        prev = cx.n[k] - prev - H_TORUS[k]
    return np.array(S + lm)


def wilson(g):
    """ln det(D + m) of the EX-GC202 Wilson fermion (r = 1): ln|det K| - 4 sum ln V, exact dense"""
    K = g.operator(MASS, 1.0); K = K.toarray() if sp.issparse(K) else np.asarray(K); return float(np.linalg.slogdet(K)[1] - 4 * np.log(g.V).sum())


def values(cx, cb, Y, met, box):
    """per metric: DK pieces (8), GC203 scalar F (Voronoi) and sum ln V, Wilson ln det(D+m), risky count"""
    X = met.remap(Y); ell = lengths(cx, met, X, box); Mw, V = whitney(cx, ell); g = F.Geo(cb, X, met); s = lnw(g)
    return dict(dk=dk(cx, Mw).tolist(), scalar=float(s[0]), lnV=float(s[1]), wilson=wilson(g), risky=int(g.nrisky), vol=float(V.sum()))


def network(seed, box=BOX, chs=CHS, dl=DL, log=lambda *a: None):
    t0 = time.process_time(); Lz = float(box[2]); rng = np.random.default_rng(seed); Y = rng.random((rng.poisson(box.prod()), 4)) * box
    flat = Ripple('tt1', 0., 1, Lz); cb = F.Combi(Y, flat, box); cx = Cx(cb); t1 = time.process_time()
    out = dict(seed=int(seed), N=cb.N, incomplete=int(cb.incomplete), box=box.tolist(), dl=dl, mass=MASS, counts=cx.n, star_count_bad=int((cx.count != 5).sum()), t_setup=t1 - t0)
    base = values(cx, cb, Y, flat, box); out['base'] = base; out['d2'] = {}; out['risky'] = {}; log('setup %.0f s' % (time.process_time() - t0), cx.n)
    for ch in chs:
        a, b = (values(cx, cb, Y, metric(ch, e, Lz), box) for e in (dl, -dl)); f = lambda q: ((np.array(a[q]) + np.array(b[q]) - 2 * np.array(base[q])) / dl ** 2).tolist()
        out['d2'][ch] = {q: f(q) for q in ('dk', 'scalar', 'lnV', 'wilson')}; out['risky'][ch] = [a['risky'], b['risky']]; log(ch, '%.0f s' % (time.process_time() - t0))
    out['cpu_s'] = time.process_time() - t0; return out


def seed_of(s): return int(np.random.SeedSequence([20261228, 227, s]).generate_state(1)[0])


def job(s):
    r = network(seed_of(s), log=lambda *a: print(s, *a, flush=True)); r.update(s=s, meta=dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__)); return r


def run(stop, res, nmax=200):
    W = int(os.environ.get('MODELG_WORKERS', 4)); (OUT / 'records').mkdir(parents=True, exist_ok=True); f = lambda s: OUT / 'records' / f's{s:03d}.json'
    todo = [s for s in range(nmax) if not f(s).exists()]; used = sum(json.loads(p.read_text())['cpu_s'] for p in (OUT / 'records').glob('s*.json')) / 3600; go = []
    with Pool(W, maxtasksperchild=1) as p:
        while todo or go:
            while todo and len(go) < W and used + (len(go) + 1) * res <= stop: go.append(p.apply_async(job, (todo.pop(0),)))
            if not go: break
            time.sleep(1)
            for q in [q for q in go if q.ready()]: r = q.get(); f(r['s']).write_text(json.dumps(r) + '\n'); used += r['cpu_s'] / 3600; go.remove(q); print('done', r['s'], 'used %.3f core-h' % used, flush=True)


# ---------------------------------------------------------------- checks
def direct(cx, M, m=MASS):
    """1/2 sum_k ln det(Delta_k + m^2), dense (small complexes only)"""
    tot = 0.
    for k in range(5):
        Mk = M[k].toarray(); A = np.zeros_like(Mk)
        if k < 4: A += (cx.D[k].T @ M[k + 1] @ cx.D[k]).toarray()
        if k > 0: A += (M[k] @ cx.D[k - 1]).toarray() @ np.linalg.inv(M[k - 1].toarray()) @ (cx.D[k - 1].T @ M[k]).toarray()
        tot += .5 * (np.linalg.slogdet(A + m * m * Mk)[1] - np.linalg.slogdet(Mk)[1])
    return tot


def test():
    """G1 identity on a small rippled box; G2 flat-box spectrum: harmonic counts and DK = union of Hodge spectra (periodic cubic-ish check by ranks)"""
    box = np.array([3., 3., 4., 3.]); rng = np.random.default_rng(5); Y = rng.random((rng.poisson(box.prod()), 4)) * box; flat = Ripple('tt1', 0., 1, 4.); cb = F.Combi(Y, flat, box); cx = Cx(cb)
    o = dict(N=cb.N, counts=cx.n, star_count_bad=int((cx.count != 5).sum()), euler=int(sum((-1) ** k * n for k, n in enumerate(cx.n))), d2zero=[float(abs(cx.D[k + 1] @ cx.D[k]).max()) for k in range(3)])
    ranks = [np.linalg.matrix_rank(cx.D[k].toarray()) for k in range(4)]; o['betti'] = [int(cx.n[k] - (ranks[k] if k < 4 else 0) - (ranks[k - 1] if k > 0 else 0)) for k in range(5)]
    met = metric('tt1_cos1', 0.005, 4.); X = met.remap(Y); M, V = whitney(cx, lengths(cx, met, X, box)); s = dk(cx, M); o['identity'] = [float(s[:4].sum() + 8 * math.log(MASS ** 2)), float(direct(cx, M))]
    o['volume_vs_box'] = [float(V.sum()), float(box.prod())]; print(json.dumps(o)); return o


def gate():
    """G3: amplitude 3e-4 vs 6e-4 on one network (all fields), and timing of one full network"""
    t = time.process_time(); a = network(seed_of(1000), dl=3e-4, log=lambda *x: print(*x, flush=True)); ta = time.process_time() - t; b = network(seed_of(1000), dl=6e-4, chs=['tt1_cos1', 'tt1_uni'])
    o = dict(cpu_network_s=ta, a=a, b=b); (OUT / 'gate.json').write_text(json.dumps(o, indent=1) + '\n')
    for ch in ('tt1_cos1', 'tt1_uni'):
        for q in ('dk', 'scalar', 'wilson'): print(ch, q, np.round(a['d2'][ch][q], 3), np.round(b['d2'][ch][q], 3))
    print('cpu per network %.0f s' % ta)


if __name__ == '__main__':
    c = sys.argv[1]
    if c == 'test': OUT.mkdir(exist_ok=True); (OUT / 'test.json').write_text(json.dumps(test(), indent=1) + '\n')
    elif c == 'gate': gate()
    else: run(float(sys.argv[2]), float(sys.argv[3]))
