"""EX-GC233 (EXPLORATORY; CVM is our construction): substrate-built boson partners for the corrected Wilson fermion on the 4D random network.
Partners = the fermion's own operator with the spin connection switched off (link spin transports U -> 1, same stars, lengths, directions, Wilson term):
weight det(D_free + m)^(-1) per Dirac fermion, i.e. ln W = ln|det(D + m)| - ln|det(D_free + m)|.  On a flat network U = 1, so the two spectra, the spurious
Wilson band included, cancel exactly (a Frolov-Fursaev-Zelnikov-type matched heavy sector built by the rule itself).  The fermion carries the EX-GC229
holonomy Lichnerowicz term (fermion only: the partners are spin-free).  Engine = EX-GC229 perturbative second derivatives; shear channels.
python src/exgc233.py gate | run <stop core-h> <reserve>"""
import os
os.environ.setdefault('GC202_DL', '3e-4')
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import json, platform, sys, time
from multiprocessing import Pool
import numpy as np, scipy.sparse as sp
import exgc229 as E
from exgc203 import F, Ripple, lnw, met as met203
OUT = E.Path(__file__).resolve().parents[1] / 'results/EX-GC233'; BOX = np.array([4., 4., 16., 4.]); CHS = ['tt1_uni', 'tt1_cos1', 'tt1_sin1', 'tt1_cos2', 'tt1_sin2']; RS = [0.5, 1.0]; MASS = 0.6


def op(g, r, free=False):
    if not free: return g.operator(MASS, r)
    U = g.U; g.U = np.broadcast_to(np.eye(4, dtype=complex), U.shape).copy()
    try: return g.operator(MASS, r)
    finally: g.U = U


def network(seed, r, box=BOX, dl=E.DL, chs=CHS, direct=False, log=lambda *a: None):
    t0 = time.process_time(); Lz = float(box[2]); rng = np.random.default_rng(seed); Y = rng.random((rng.poisson(box.prod()), 4)) * box
    flat = Ripple('tt1', 0., 1, Lz); cb = F.Combi(Y, flat, box); cx = E.attach_vertices(E.Cx(cb)); g0 = F.Geo(cb, Y, flat, risky=np.zeros(cb.N, bool))
    K0 = op(g0, r); K0f = op(g0, r, True); G = np.linalg.inv(K0.toarray()); GT = G.T; dG = np.diag(G).copy(); s0 = lnw(g0)
    out = dict(seed=int(seed), N=cb.N, incomplete=int(cb.incomplete), box=box.tolist(), dl=dl, mass=MASS, r=r, flat_free_diff=float(abs(K0 - K0f).max()), d2={}, risky={})
    for ch in chs:
        M = [met203(ch, e, Lz) for e in (dl, -dl)]; X = [m.remap(Y) for m in M]; Gs = [F.Geo(cb, x, m) for x, m in zip(X, M)]
        res = {}
        for name, free in (('fermion', False), ('boson', True)):
            K = [op(g, r, free) for g in Gs]; K1 = (K[0] - K[1]) / (2 * dl); K2 = (K[0] + K[1] - 2 * K0) / dl ** 2; P = np.asarray(G @ K1)
            res[name] = float(np.real(K2.multiply(GT).sum() - E.bsum(P, P)))
            if name == 'fermion':
                PGd = E.brow(P, G); ck = E.common(g0, *Gs); rg = [E.holo_R(E.tri_links(cx, g, ck), g) for g in Gs]; R0 = E.holo_R(E.tri_links(cx, g0, ck), g0)
                Dg = [(r / 8) * E.alen(g) * g.V * q for g, q in zip(Gs, rg)]; Dg0 = (r / 8) * E.alen(g0) * g0.V * R0
                v1 = np.repeat((Dg[0] - Dg[1]) / (2 * dl), 4); v2 = np.repeat((Dg[0] + Dg[1] - 2 * Dg0) / dl ** 2, 4)
                res['fermion_holonomy'] = res['fermion'] + float(np.real(dG @ v2 - 2 * PGd @ v1 - E.bquad(G, v1)))
            if direct:
                ld = lambda A: float(np.linalg.slogdet(A.toarray())[1]); res[name + '_direct'] = (ld(K[0]) + ld(K[1]) - 2 * ld(K0)) / dl ** 2
        lv = [4 * np.log(g.V).sum() for g in Gs]; lV0 = 4 * np.log(g0.V).sum(); res['cells'] = (lv[0] + lv[1] - 2 * lV0) / dl ** 2
        sc = [lnw(g)[0] for g in Gs]; res['scalar'] = float((sc[0] + sc[1] - 2 * s0[0]) / dl ** 2)
        res['pair_plain'] = res['fermion'] - res['boson']; res['pair_holonomy'] = res['fermion_holonomy'] - res['boson']
        out['d2'][ch] = res; out['risky'][ch] = [g.nrisky for g in Gs]; log(ch, '%.0f s' % (time.process_time() - t0), {k: round(v, 4) for k, v in res.items()})
    out['cpu_s'] = time.process_time() - t0; return out


def seed_of(s): return int(np.random.SeedSequence([20261229, 233, s]).generate_state(1)[0])


def job(a):
    s, r = a; t = network(seed_of(s), r); t.update(s=s, meta=dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__)); return t


def run(stop, res):
    W = int(os.environ.get('MODELG_WORKERS', 4)); (OUT / 'records').mkdir(parents=True, exist_ok=True); f = lambda s, r: OUT / 'records' / f'r{r}_s{s:02d}.json'
    todo = [(s, r) for s in range(3) for r in RS if not f(s, r).exists()]; used = 0.0; go = []
    with Pool(W, maxtasksperchild=1) as p:
        while todo or go:
            while todo and len(go) < W and used + (len(go) + 1) * res <= stop: go.append(p.apply_async(job, (todo.pop(0),)))
            if not go: break
            time.sleep(2)
            for q in [q for q in go if q.ready()]: t = q.get(); f(t['s'], t['r']).write_text(json.dumps(t) + '\n'); used += t['cpu_s'] / 3600; go.remove(q); print('done', t['s'], t['r'], 'used %.3f' % used, flush=True)


def gate():
    OUT.mkdir(parents=True, exist_ok=True); box = np.array([4., 4., 8., 4.]); t = time.process_time()
    a = network(seed_of(1000), 1.0, box=box, chs=['tt1_uni', 'tt1_cos1'], direct=True, log=lambda *q: print(*q, flush=True))
    b = network(seed_of(1000), 1.0, box=box, chs=['tt1_uni', 'tt1_cos1'], dl=2 * E.DL)
    o = dict(G1_flat_free_diff=a['flat_free_diff'], G2=a['d2'], G3_amp={c: {k: [a['d2'][c][k], b['d2'][c][k]] for k in ('fermion', 'boson', 'pair_holonomy')} for c in a['d2']}, cpu_s=time.process_time() - t)
    (OUT / 'gate.json').write_text(json.dumps(o, indent=1) + '\n'); print(json.dumps(o, indent=1))


if __name__ == '__main__':
    gate() if sys.argv[1] == 'gate' else run(float(sys.argv[2]), float(sys.argv[3]))
