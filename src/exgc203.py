"""EX-GC203: ONE ordinary real scalar field on the rebuilt 4D Poisson network of EX-GC202 (same cells, same seeds), cell volumes divided out.
Action (1/2) sum_links (|*e|/l)(phi_i - phi_j)^2 + (m^2/2) sum V phi^2 = (1/2) phi K phi;  F = ln weight = -(1/2) ln det(V^-1 K) = -(1/2)(ln det K - sum ln V), exact dense Cholesky.
Two uniform changes cancel the placement noise: uniform shear for the shear ripple, and for the size ripple the uniform squeeze diag(1,1,-3,1) (what a very long size ripple
is locally, at fixed number of points): cos + sin = F'' + 4 F' of the squeeze as k -> 0; both have mean zero on Poisson points.
Fermion (Wilson r = 1, mass 0.6) is also measured for the squeeze only, which completes EX-GC202.  python src/exgc203.py run <stop core-h> <reserve> | gate"""
import json, os, platform, sys, time
os.environ.setdefault('GC202_DL', '1e-4')                        # amplitude; converged to 0.1% (gate_amplitude.json)
from multiprocessing import Pool
from exgc202 import B, CH, D2, DL, F, N, Path, Ripple, Solver, fast_logmap, _slow, metric, np
import scipy.linalg as sl
OUT = Path(__file__).resolve().parents[1] / 'results/EX-GC203'; BOX = np.array([6., 6., 16., 6.]); MASS = (.2, .6, 1.2); NS = 8
CHS = ['tt1_uni', 'squeeze', 'tt1_cos1', 'tt1_sin1', 'tt1_cos2', 'tt1_sin2'] + [f'conf1_{p}{n}' for n in (1, 2, 3) for p in ('cos', 'sin')]


def met(ch, e, Lz): return B.Metric('const', L=Lz, d=4, M=np.diag(np.exp(2 * e * np.array([1, 1, -3, 1.])))) if ch == 'squeeze' else metric(ch, e, Lz)


def lnw(g):
    """[F(mass) ..., sum ln V]"""
    n = g.N; w = g.star / g.l; K = np.zeros((n, n)); np.add.at(K, (g.i, g.j), -w); np.add.at(K, (g.j, g.i), -w); D = -K.sum(1); d0 = np.diag_indices(n); lv = np.log(g.V).sum(); out = []; base = K[d0] + D
    for m in MASS:
        A = K.copy(); A[d0] = base + m * m * g.V; c, info = sl.lapack.dpotrf(A, lower=1, overwrite_a=1); assert info == 0; out.append(-np.log(np.diag(c)).sum() + lv / 2)
    return np.array(out + [lv])


def network(seed, box, chs=CHS, fermion=True, Y=None, log=lambda *a: None):
    t0 = time.process_time(); Lz = float(box[2]); rng = np.random.default_rng(seed); Y = rng.random((rng.poisson(box.prod()), 4)) * box if Y is None else Y
    flat = Ripple('tt1', 0., 1, Lz); cb = F.Combi(Y, flat, box); g0 = F.Geo(cb, Y, flat, risky=np.zeros(cb.N, bool)); f0 = lnw(g0); out = dict(seed=int(seed), N=cb.N, incomplete=int(cb.incomplete), box=box.tolist(), masses=MASS, d1={}, d2={}); log('setup')
    for ch in chs:
        G = [F.Geo(cb, (M := met(ch, e, Lz)).remap(Y), M) for e in (DL, -DL)]; a, b = lnw(G[0]), lnw(G[1]); out['d1'][ch] = ((a - b) / (2 * DL)).tolist(); out['d2'][ch] = ((a + b - 2 * f0) / DL ** 2).tolist()
        if ch == 'squeeze' and fermion:
            col = D2.colours(g0, 1); nc = int(col.max() + 1); prng = np.random.default_rng(seed + 1); Z = np.zeros((4 * cb.N, 4 * nc), complex); ph = np.exp(.5j * np.pi * prng.integers(0, 4, cb.N))
            for s in range(4): Z[4 * np.arange(cb.N) + s, 4 * col + s] = ph
            K0 = g0.operator(.6); S = Solver(K0); y = S.solve(Z, H=True); Kp, Km = (g.operator(.6) for g in G); K1 = (Kp - Km) / (2 * DL); K2 = (Kp + Km - 2 * K0) / DL ** 2; tr = lambda u, v: float(np.real(np.sum(u.conj() * v)))
            lv = [4 * np.log(g.V).sum() for g in (g0, *G)]; k1 = tr(y, K1 @ Z); out['fermion'] = dict(d1_lndetK=k1, d2_lndetK=tr(y, K2 @ Z) - tr(y, K1 @ S.solve(K1 @ Z)), d1_4lnV=(lv[1] - lv[2]) / (2 * DL), d2_4lnV=(lv[1] + lv[2] - 2 * lv[0]) / DL ** 2)
        log(ch, '%.0f s' % (time.process_time() - t0))
    out['cpu_s'] = time.process_time() - t0; return out


def job(s):
    r = network(int(np.random.SeedSequence([20261226, 202, s]).generate_state(1)[0]), BOX, log=lambda *a: print(s, *a, flush=True)); r.update(s=s, meta=dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__)); return r


def run(stop, res):
    W = int(os.environ.get('MODELG_WORKERS', 4)); (OUT / 'records').mkdir(parents=True, exist_ok=True); f = lambda s: OUT / 'records' / f's{s:02d}.json'; todo = [s for s in range(NS) if not f(s).exists()]; used = 0.; go = []
    with Pool(W, maxtasksperchild=1) as p:
        while todo or go:
            while todo and len(go) < W and used + (len(go) + 1) * res <= stop: go.append(p.apply_async(job, (todo.pop(0),)))
            if not go: break
            time.sleep(1)
            for q in [q for q in go if q.ready()]: r = q.get(); f(r['s']).write_text(json.dumps(r) + '\n'); used += r['cpu_s'] / 3600; go.remove(q); print('done', r['s'], 'used %.3f core-h' % used, flush=True)


def gate():
    """engine against the ORIGINAL construction (exgc139.Curved, own geodesic code), box (4,4,8,4)"""
    b = np.array([4., 4., 8., 4.]); Y = np.random.default_rng(203000001).random((512, 4)) * b; o = {}; E = 5e-3; T = N.GammaTable
    def full(ch, e):
        M = met(ch, e, 8.); N.logmap = _slow; N.GammaTable = lambda m, L, **k: T(m, 8., **k)
        try: return lnw(N.Curved(M.remap(Y), M, b))
        finally: N.GammaTable = T; N.logmap = fast_logmap
    chs = sys.argv[2].split(','); r = network(1, b, chs, False, Y); f0 = full('tt1_uni', 0.)
    for ch in chs: p, m = full(ch, E), full(ch, -E); o[ch] = dict(original=((p + m - 2 * f0) / E ** 2).tolist(), engine=r['d2'][ch], original_d1=((p - m) / (2 * E)).tolist(), engine_d1=r['d1'][ch])
    OUT.mkdir(exist_ok=True); (OUT / f'gate_{chs[0]}.json').write_text(json.dumps(o, indent=1)); print(json.dumps(o))


if __name__ == '__main__': run(float(sys.argv[2]), float(sys.argv[3])) if sys.argv[1] == 'run' else gate()
