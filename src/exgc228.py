"""EX-GC228 (EXPLORATORY; CVM is our construction): the Lichnerowicz-corrected Wilson fermion of EX-GC227 Stage C on the GC203 two-ripple test (one G),
with the curvature taken two ways: (m) the imposed metric's scalar curvature at each point, (g) the network's own Regge deficit angles,
R_i V_i = (2/3) sum_{triangles t at i} A_t delta_t, from the geodesic edge lengths of the fixed Delaunay complex (exgc227.Cx).
Doubler term added per point: (r/8) a_i R_i V_i (spin identity), a_i = sum star l^2 / sum star l.
Second derivatives are taken by exact second-order perturbation about the flat network (one dense inverse per network):
  d2 ln det(K + Delta) = tr G (K2 + D2) - tr G (K1 + D1) G (K1 + D1),  K1, K2 (D1, D2) = central differences of the assembled operators at +-dl.
Scoring = the EX-GC203 rules (exgc203_score.py): shear long wave from n = 1, 2; size from n = 1, 2, 3 minus the squeeze; one-G ratio rule.
python src/exgc228.py gate | run <stop core-h> <reserve>"""
import os
os.environ.setdefault('GC202_DL', '3e-4')
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import json, platform, sys, time
from multiprocessing import Pool
import numpy as np, scipy.sparse as sp
from exgc203 import B, DL, F, Path, Ripple, lnw, met as met203
from exgc227 import Cx, lengths
from exgc227c import ricci_scalar, alen
import exgc203
OUT = Path(__file__).resolve().parents[1] / 'results/EX-GC228'; BOX = np.array([4., 4., 16., 4.]); MASS = 0.6; R_W = 1.0
CHS = ['tt1_uni', 'squeeze', 'tt1_cos1', 'tt1_sin1', 'tt1_cos2', 'tt1_sin2'] + [f'conf1_{p}{n}' for n in (1, 2, 3) for p in ('cos', 'sin')]
exgc203.MASS = (MASS,); NS = 4


def regge_RV(cx, ell):
    """per-vertex integrated curvature (2/3) sum A_t delta_t and the max |deficit|"""
    l2 = ell[cx.tedge] ** 2 * (1 - np.eye(5))[None]; G = (l2[:, 0, 1:, None] + l2[:, 0, None, 1:] - l2[:, 1:, 1:]) / 2   # Gram of edge vectors from vertex 0
    Hi = np.linalg.inv(G); H = np.zeros((len(G), 5, 5)); H[:, 1:, 1:] = Hi; H[:, 0, 1:] = H[:, 1:, 0] = -Hi.sum(2); H[:, 0, 0] = Hi.sum((1, 2))   # grad lambda_a . grad lambda_b
    subs, tri = cx.tface[2]                                                                                                     # 10 triangles per simplex
    nT = cx.n[2]; ang = np.zeros(nT)
    for c, s in enumerate(subs):
        k, l = [q for q in range(5) if q not in s]                                                                            # the two facets that share triangle s
        hkl, hkk, hll = H[:, k, l], H[:, k, k], H[:, l, l]; th = np.arctan2(np.sqrt(np.maximum(hkk * hll - hkl ** 2, 0)), -hkl); np.add.at(ang, tri[:, c], th)
    delta = 2 * np.pi - ang
    sa = np.array(subs)                                                                                                         # area of each triangle from one simplex containing it
    flat_idx = tri.ravel(); ids, pos = np.unique(flat_idx, return_index=True); ts, cs = np.divmod(pos, len(subs)); ss = sa[cs]; A = np.zeros(nT); vid = np.zeros((nT, 3), np.int64)
    p, q, r = ss[:, 0], ss[:, 1], ss[:, 2]
    T = cx.tedge; x, y, z = ell[T[ts, p, q]] ** 2, ell[T[ts, p, r]] ** 2, ell[T[ts, q, r]] ** 2
    A[ids] = 0.25 * np.sqrt(np.maximum(4 * x * y - (x + y - z) ** 2, 0))
    vid[ids] = np.stack([cx.vert[ts, p], cx.vert[ts, q], cx.vert[ts, r]], 1)
    RV = np.zeros(cx.nv); np.add.at(RV, vid.ravel(), np.repeat(2 / 3 * A * delta, 3)); return RV, float(np.abs(delta).max()), float((2 * A * delta).sum())


def attach_vertices(cx):
    cx.vert = np.array([[v for v, _ in key] for key in cx.top]); cx.nv = int(cx.vert.max()) + 1; return cx


def metR(ch, M, X, e, Lz, h=1e-2):
    """R(e) at points X = e R1 + e^2 R2 (R1, R2 from +-h; avoids the finite-difference noise of R at tiny amplitude)"""
    if not ch.startswith(('tt1_c', 'tt1_s', 'conf1')): return np.zeros(len(X))
    from exgc202 import metric
    a = ricci_scalar(metric(ch, h, Lz), X); b = ricci_scalar(metric(ch, -h, Lz), X); return e * (a - b) / (2 * h) + e ** 2 * (a + b) / (2 * h ** 2)


def network(seed, box=BOX, dl=DL, chs=CHS, log=lambda *a: None, direct=False):
    t0 = time.process_time(); Lz = float(box[2]); rng = np.random.default_rng(seed); Y = rng.random((rng.poisson(box.prod()), 4)) * box
    flat = Ripple('tt1', 0., 1, Lz); cb = F.Combi(Y, flat, box); cx = attach_vertices(Cx(cb)); g0 = F.Geo(cb, Y, flat, risky=np.zeros(cb.N, bool))
    K0 = g0.operator(MASS, R_W); G = np.linalg.inv(K0.toarray()); GT = G.T.copy(); dG = np.diag(G).copy(); GG = G * GT
    RV0, dmax0, tot0 = regge_RV(cx, lengths(cx, flat, Y, box)); s0 = lnw(g0); lV0 = 4 * np.log(g0.V).sum()
    out = dict(seed=int(seed), N=cb.N, incomplete=int(cb.incomplete), box=box.tolist(), dl=dl, mass=MASS, r=R_W, flat_deficit_max=dmax0, flat_RV_max=float(np.abs(RV0).max()),
               t_setup=time.process_time() - t0, d1={}, d2={}, risky={}, regge_total={}); log('setup %.0f s' % out['t_setup'])
    for ch in chs:
        M = [met203(ch, e, Lz) for e in (dl, -dl)]; X = [m.remap(Y) for m in M]; Gs = [F.Geo(cb, x, m) for x, m in zip(X, M)]; K = [g.operator(MASS, R_W) for g in Gs]
        K1 = (K[0] - K[1]) / (2 * dl); K2 = (K[0] + K[1] - 2 * K0) / dl ** 2; P = (K1.T @ GT).T                                  # P = G K1
        d1p = K1.multiply(GT).sum(); d2p = K2.multiply(GT).sum() - (P * P.T).sum(); PGd = (P * GT).sum(1)
        lv = [4 * np.log(g.V).sum() for g in Gs]; sc = [lnw(g)[0] for g in Gs]
        rg = [regge_RV(cx, lengths(cx, m, x, box)) for m, x in zip(M, X)]
        Dm = [(R_W / 8) * alen(g) * g.V * metR(ch, m, x, e, Lz) for g, m, x, e in zip(Gs, M, X, (dl, -dl))]
        Dg = [(R_W / 8) * alen(g) * q[0] for g, q in zip(Gs, rg)]; Dg0 = (R_W / 8) * alen(g0) * RV0
        res1 = dict(wilson=float(np.real(d1p)) - (lv[0] - lv[1]) / (2 * dl)); res2 = dict(wilson=float(np.real(d2p)) - (lv[0] + lv[1] - 2 * lV0) / dl ** 2)
        for name, D, D0 in (('metric', Dm, 0.), ('regge', Dg, Dg0)):
            v1 = np.repeat((D[0] - D[1]) / (2 * dl), NS); v2 = np.repeat((D[0] + D[1] - 2 * D0) / dl ** 2, NS)
            res1[name] = res1['wilson'] + float(np.real(dG @ v1))
            res2[name] = res2['wilson'] + float(np.real(dG @ v2 - 2 * PGd @ v1 - v1 @ GG @ v1))
        res1['scalar'] = float((sc[0] - sc[1]) / (2 * dl)); res2['scalar'] = float((sc[0] + sc[1] - 2 * s0[0]) / dl ** 2)
        if direct:                                                                                                               # separate path: dense slogdet of the assembled operators
            ld = lambda A: float(np.linalg.slogdet(A.toarray())[1]); w = [ld(k) for k in K]; w0 = ld(K0)
            res2['wilson_direct'] = (w[0] + w[1] - 2 * w0) / dl ** 2 - (lv[0] + lv[1] - 2 * lV0) / dl ** 2
            for name, D, D0 in (('metric', Dm, np.zeros(cb.N)), ('regge', Dg, Dg0)):
                w = [ld(k + sp.diags(np.repeat(d, NS).astype(complex))) for k, d in zip(K, D)]; wz = ld(K0 + sp.diags(np.repeat(D0, NS).astype(complex)))
                res2[name + '_direct'] = (w[0] + w[1] - 2 * wz) / dl ** 2 - (lv[0] + lv[1] - 2 * lV0) / dl ** 2
        out['d1'][ch] = res1; out['d2'][ch] = res2; out['risky'][ch] = [g.nrisky for g in Gs]; out['regge_total'][ch] = [q[2] for q in rg]
        log(ch, '%.0f s' % (time.process_time() - t0), {k: round(v, 4) for k, v in res2.items()})
    out['cpu_s'] = time.process_time() - t0; return out


def seed_of(s): return int(np.random.SeedSequence([20261228, 228, s]).generate_state(1)[0])


def job(s):
    r = network(seed_of(s)); r.update(s=s, meta=dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__)); return r


def run(stop, res, nmax=400):
    W = int(os.environ.get('MODELG_WORKERS', 4)); (OUT / 'records').mkdir(parents=True, exist_ok=True); f = lambda s: OUT / 'records' / f's{s:03d}.json'
    todo = [s for s in range(nmax) if not f(s).exists()]; used = sum(json.loads(p.read_text())['cpu_s'] for p in (OUT / 'records').glob('s*.json')) / 3600; go = []
    with Pool(W, maxtasksperchild=2) as p:
        while todo or go:
            while todo and len(go) < W and used + (len(go) + 1) * res <= stop: go.append(p.apply_async(job, (todo.pop(0),)))
            if not go: break
            time.sleep(2)
            for q in [q for q in go if q.ready()]: r = q.get(); f(r['s']).write_text(json.dumps(r) + '\n'); used += r['cpu_s'] / 3600; go.remove(q); print('done', r['s'], 'used %.3f core-h' % used, flush=True)


def gate():
    """G1 flat deficits ~0; G2 Regge total vs smooth integral of sqrt(g) R at e = 0.02 (conf1 n = 1: 6 int (d sigma)^2 = 3 e^2 k^2 V); G3 perturbative = direct (small box);
    G4 amplitude 3e-4 vs 6e-4 (small box)"""
    OUT.mkdir(parents=True, exist_ok=True); o = {}; t = time.process_time(); box = np.array([4., 4., 8., 4.]); Lz = 8.
    rng = np.random.default_rng(seed_of(1000)); Y = rng.random((rng.poisson(box.prod()), 4)) * box; flat = Ripple('tt1', 0., 1, Lz); cb = F.Combi(Y, flat, box); cx = attach_vertices(Cx(cb))
    o['G1_flat'] = regge_RV(cx, lengths(cx, flat, Y, box))[1:]
    k = 2 * np.pi / Lz; e = 0.02
    for ch in ('conf1_cos1', 'tt1_cos1'):
        m = met203(ch, e, Lz); X = m.remap(Y); RV, dm, tot = regge_RV(cx, lengths(cx, m, X, box)); sm = metR(ch, m, X, e, Lz)
        o['G2_' + ch] = dict(regge_total=tot, target=(3 * e ** 2 * k ** 2 * box.prod() if ch.startswith('conf') else 0.0), max_deficit=dm, corr_pointwise=float(np.corrcoef(RV, sm * F.Geo(cb, X, m).V)[0, 1]))
    chs = ['tt1_uni', 'tt1_cos1', 'conf1_cos1', 'squeeze']
    a = network(seed_of(1000), box=box, chs=chs, direct=True, log=lambda *q: print(*q, flush=True)); b = network(seed_of(1000), box=box, chs=chs, dl=2 * DL)
    o['G3'] = {c: a['d2'][c] for c in chs}; o['G4'] = {c: {q: [a['d2'][c][q], b['d2'][c][q]] for q in ('wilson', 'metric', 'regge', 'scalar')} for c in chs}; o['cpu_s'] = time.process_time() - t
    (OUT / 'gate.json').write_text(json.dumps(o, indent=1) + '\n'); print(json.dumps(o, indent=1))


if __name__ == '__main__':
    gate() if sys.argv[1] == 'gate' else run(float(sys.argv[2]), float(sys.argv[3]))
