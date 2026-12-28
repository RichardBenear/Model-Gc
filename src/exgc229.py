"""EX-GC229 (EXPLORATORY; CVM is our construction): the curvature in the EX-GC227 Lichnerowicz doubler term supplied by the network itself, from the
holonomy of the fermion's own link transports (Geo.R, the SO(4) part of what the spinor hops use) around every Delaunay triangle.
Per point i: least-squares fit of a symmetric 6x6 curvature operator M (bivector basis) to  Omega(H_t) = SIGN * M . alpha_t  over all triangles t at i,
H_t = T(i<-j) T(j<-k) T(k<-i), S_t = projected area bivector (u_ij ^ u_ik)/2 (u = l * link direction in i frame), Omega_ab = sum_{c<d} R_abcd S^cd;  R_i = 2 trace M.
SIGN is a convention fixed once by gate G2 (size ripple, where the smooth R is first order), not fitted.
Engine otherwise = EX-GC228 (exact second-order perturbation, the 12 GC203 channels, the metric-R term recorded alongside).
python src/exgc229.py gate | run <stop core-h> <reserve>"""
import os
os.environ.setdefault('GC202_DL', '3e-4')
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import json, platform, sys, time
from multiprocessing import Pool
import numpy as np, scipy.sparse as sp
from exgc203 import B, DL, F, Path, Ripple, lnw, met as met203
from exgc227 import Cx
from exgc227c import alen
from exgc228 import CHS, MASS, R_W, NS, metR, attach_vertices
import exgc203
exgc203.MASS = (MASS,)
OUT = Path(__file__).resolve().parents[1] / 'results/EX-GC229'; BOX = np.array([4., 4., 16., 4.]); SIGN = float(os.environ.get('GC229_SIGN', 1.0))
PAIRS = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]; IU = np.triu_indices(6)


def _tri_keys(cx):
    """cached: per (triangle, apex) the apex id and the 4 link keys (a-b, b-c, c-a, a-c) with orientation flags; independent of the metric"""
    if hasattr(cx, '_tk'): return cx._tk
    def key(pa, pb):
        (va, oa), (vb, ob) = pa, pb; o = tuple(x - y for x, y in zip(ob, oa))
        return ((va, vb, o), 1) if va < vb else ((vb, va, tuple(-x for x in o)), -1)        # stored R maps the second point's frame to the first's
    out = []
    for k3 in cx.faces[2]:
        for a in range(3):
            p = [k3[a], k3[(a + 1) % 3], k3[(a + 2) % 3]]; out.append((p[0][0], key(p[0], p[1]), key(p[1], p[2]), key(p[2], p[0]), key(p[0], p[2])))
    cx._tk = out; return out


def tri_links(cx, g, keep=None):
    """link indices and orientation flags in Geo g of a-b, b-c, c-a, a-c for every (triangle, apex) whose links all exist in g and in keep
    (keep = the links present at 0 and +-dl, so the triangle set and hence R(e) is smooth in e)"""
    look = {k: e for e, k in enumerate(g.keys)}; keep = look if keep is None else keep; rows = []
    for ap, *L in _tri_keys(cx):
        if all(q[0] in keep and q[0] in look for q in L): rows.append([ap] + [x for q in L for x in (look[q[0]], q[1])])
    t = np.array(rows, np.int64); return t[:, 0], t[:, 1:3], t[:, 3:5], t[:, 5:7], t[:, 7:9]


BLK = 1024


def bsum(A, B_):
    """sum(A * B_.T) in row blocks (no n x n temporaries)"""
    return sum((A[a:a + BLK] * B_[:, a:a + BLK].T).sum() for a in range(0, len(A), BLK))


def brow(A, B_):
    """(A * B_.T).sum(1) in row blocks"""
    return np.concatenate([(A[a:a + BLK] * B_[:, a:a + BLK].T).sum(1) for a in range(0, len(A), BLK)])


def bquad(G, v):
    """v . (G * G.T) . v in row blocks"""
    return sum(v[a:a + BLK] @ (G[a:a + BLK] * G[:, a:a + BLK].T) @ v for a in range(0, len(G), BLK))


def common(*gs):
    s = set(gs[0].keys)
    for g in gs[1:]: s &= set(g.keys)
    return s


def holo_R(tl, g):
    apex, ab, bc, ca, ac = tl
    T = lambda q: np.where((q[:, 1] == 1)[:, None, None], g.R[q[:, 0]], np.swapaxes(g.R[q[:, 0]], 1, 2))   # T(first <- second)
    H = T(ab) @ T(bc) @ T(ca); Om = 0.5 * (H - np.swapaxes(H, 1, 2))
    u = lambda q: np.where((q[:, 1] == 1)[:, None], g.l[q[:, 0], None] * g.ni[q[:, 0]], g.l[q[:, 0], None] * g.nj[q[:, 0]])   # tangent at the first point
    ub, uc = u(ab), u(ac); A = 0.5 * (ub[:, :, None] * uc[:, None, :] - uc[:, :, None] * ub[:, None, :])
    w = np.stack([Om[:, a, b] for a, b in PAIRS], 1); al = np.stack([A[:, a, b] for a, b in PAIRS], 1)   # Omega_ab = sum_{c<d} R_abcd S^cd (S = projected area), so M = R_PQ, R = 2 tr M
    # unknowns: upper triangle of symmetric M (21); design rows: for output p, d w_p / d M_{rs} = al_s [p==r] + al_r [p==s] (r<s), al_r [p==r] (r==s)
    nU = len(IU[0]); D = np.zeros((len(w), 6, nU))
    for c, (r_, s_) in enumerate(zip(*IU)):
        D[:, r_, c] += al[:, s_]
        if r_ != s_: D[:, s_, c] += al[:, r_]
    D *= SIGN; N_ = g.N; AtA = np.zeros((N_, nU, nU)); Atb = np.zeros((N_, nU))
    np.add.at(AtA, apex, np.einsum('npi,npj->nij', D, D)); np.add.at(Atb, apex, np.einsum('npi,np->ni', D, w))
    sol = np.linalg.solve(AtA + 1e-14 * np.eye(nU)[None], Atb[..., None])[..., 0]
    diag = [c for c, (r_, s_) in enumerate(zip(*IU)) if r_ == s_]; return 2 * sol[:, diag].sum(1)


def network(seed, box=BOX, dl=DL, chs=CHS, log=lambda *a: None, direct=False):
    t0 = time.process_time(); Lz = float(box[2]); rng = np.random.default_rng(seed); Y = rng.random((rng.poisson(box.prod()), 4)) * box
    flat = Ripple('tt1', 0., 1, Lz); cb = F.Combi(Y, flat, box); cx = attach_vertices(Cx(cb)); g0 = F.Geo(cb, Y, flat, risky=np.zeros(cb.N, bool))
    K0 = g0.operator(MASS, R_W); G = np.linalg.inv(K0.toarray()); GT = G.T; dG = np.diag(G).copy()                               # GT is a view (memory)
    tl = tri_links(cx, g0); R0 = holo_R(tl, g0); s0 = lnw(g0); lV0 = 4 * np.log(g0.V).sum()
    out = dict(seed=int(seed), N=cb.N, incomplete=int(cb.incomplete), box=box.tolist(), dl=dl, mass=MASS, r=R_W, flat_R_max=float(np.abs(R0).max()), n_tri_used=int(len(tl[0])),
               t_setup=time.process_time() - t0, d1={}, d2={}, risky={}, holo_mean={}); log('setup %.0f s' % out['t_setup'])
    for ch in chs:
        M = [met203(ch, e, Lz) for e in (dl, -dl)]; X = [m.remap(Y) for m in M]; Gs = [F.Geo(cb, x, m) for x, m in zip(X, M)]; K = [g.operator(MASS, R_W) for g in Gs]
        K1 = (K[0] - K[1]) / (2 * dl); K2 = (K[0] + K[1] - 2 * K0) / dl ** 2; P = np.asarray(G @ K1)                                  # P = G K1
        d1p = K1.multiply(GT).sum(); d2p = K2.multiply(GT).sum() - bsum(P, P); PGd = brow(P, G)
        lv = [4 * np.log(g.V).sum() for g in Gs]; sc = [lnw(g)[0] for g in Gs]
        ck = common(g0, *Gs); rg = [holo_R(tri_links(cx, g, ck), g) for g in Gs]; R0 = holo_R(tri_links(cx, g0, ck), g0)
        Dm = [(R_W / 8) * alen(g) * g.V * metR(ch, m, x, e, Lz) for g, m, x, e in zip(Gs, M, X, (dl, -dl))]
        Dg = [(R_W / 8) * alen(g) * g.V * q for g, q in zip(Gs, rg)]; Dg0 = (R_W / 8) * alen(g0) * g0.V * R0; ntri = len(tri_links(cx, g0, ck)[0])
        res1 = dict(wilson=float(np.real(d1p)) - (lv[0] - lv[1]) / (2 * dl)); res2 = dict(wilson=float(np.real(d2p)) - (lv[0] + lv[1] - 2 * lV0) / dl ** 2)
        for name, D, D0 in (('metric', Dm, 0.), ('holonomy', Dg, Dg0)):
            v1 = np.repeat((D[0] - D[1]) / (2 * dl), NS); v2 = np.repeat((D[0] + D[1] - 2 * D0) / dl ** 2, NS)
            res1[name] = res1['wilson'] + float(np.real(dG @ v1))
            res2[name] = res2['wilson'] + float(np.real(dG @ v2 - 2 * PGd @ v1 - bquad(G, v1)))
        res1['scalar'] = float((sc[0] - sc[1]) / (2 * dl)); res2['scalar'] = float((sc[0] + sc[1] - 2 * s0[0]) / dl ** 2)
        if direct:                                                                                                               # separate path: dense slogdet of the assembled operators
            ld = lambda A: float(np.linalg.slogdet(A.toarray())[1]); w = [ld(k) for k in K]; w0 = ld(K0)
            res2['wilson_direct'] = (w[0] + w[1] - 2 * w0) / dl ** 2 - (lv[0] + lv[1] - 2 * lV0) / dl ** 2
            for name, D, D0 in (('metric', Dm, np.zeros(cb.N)), ('holonomy', Dg, Dg0)):
                w = [ld(k + sp.diags(np.repeat(d, NS).astype(complex))) for k, d in zip(K, D)]; wz = ld(K0 + sp.diags(np.repeat(D0, NS).astype(complex)))
                res2[name + '_direct'] = (w[0] + w[1] - 2 * wz) / dl ** 2 - (lv[0] + lv[1] - 2 * lV0) / dl ** 2
        out['d1'][ch] = res1; out['d2'][ch] = res2; out['risky'][ch] = [g.nrisky for g in Gs]; out['holo_mean'][ch] = [float(np.mean(q)) for q in rg] + [ntri]
        log(ch, '%.0f s' % (time.process_time() - t0), {k: round(v, 4) for k, v in res2.items()})
    out['cpu_s'] = time.process_time() - t0; return out


def seed_of(s): return int(np.random.SeedSequence([20261228, 229, s]).generate_state(1)[0])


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
    """G1 flat R = 0; G2 size ripple e = 1e-3: holonomy R vs metric R (sign convention, pointwise correlation, mean ratio); G3 tt1: first-order R noise;
    G4 perturbative = dense slogdet and amplitude 3e-4 vs 6e-4 on a small box"""
    OUT.mkdir(parents=True, exist_ok=True); o = dict(SIGN=SIGN); t = time.process_time(); box = np.array([4., 4., 8., 4.]); Lz = 8.
    rng = np.random.default_rng(seed_of(1000)); Y = rng.random((rng.poisson(box.prod()), 4)) * box; flat = Ripple('tt1', 0., 1, Lz); cb = F.Combi(Y, flat, box); cx = attach_vertices(Cx(cb))
    g0 = F.Geo(cb, Y, flat, risky=np.zeros(cb.N, bool)); tl = tri_links(cx, g0); o['G1_flat_max'] = float(np.abs(holo_R(tl, g0)).max()); o['n_tri_rows'] = len(tl[0])
    for ch, e in (('conf1_cos1', 1e-3), ('conf1_cos2', 1e-3), ('tt1_cos1', 1e-3)):
        m = met203(ch, e, Lz); X = m.remap(Y); g = F.Geo(cb, X, m); Rh = holo_R(tri_links(cx, g), g); Rm = metR(ch, m, X, e, Lz)
        o['G2_' + ch] = dict(mean_holo=float(Rh.mean()), rms_holo=float(np.sqrt((Rh ** 2).mean())), rms_metric=float(np.sqrt((Rm ** 2).mean())), corr=float(np.corrcoef(Rh, Rm)[0, 1]) if Rm.std() > 0 else None,
                             slope=float((Rh @ Rm) / (Rm @ Rm)) if Rm.std() > 0 else None, resid_rms=float(np.sqrt(((Rh - Rm) ** 2).mean())))
        print(ch, o['G2_' + ch], flush=True)
    chs = ['tt1_uni', 'tt1_cos1', 'conf1_cos1', 'squeeze']
    a = network(seed_of(1000), box=box, chs=chs, direct=True, log=lambda *q: print(*q, flush=True)); b = network(seed_of(1000), box=box, chs=chs, dl=2 * DL)
    o['G4'] = {c: a['d2'][c] for c in chs}; o['G4_amp'] = {c: {q: [a['d2'][c][q], b['d2'][c][q]] for q in ('wilson', 'metric', 'holonomy', 'scalar')} for c in chs}; o['cpu_s'] = time.process_time() - t
    (OUT / 'gate.json').write_text(json.dumps(o, indent=1) + '\n'); print(json.dumps(o, indent=1))


def gate_quick():
    """G1-G3 only"""
    box = np.array([4., 4., 8., 4.]); Lz = 8.; rng = np.random.default_rng(seed_of(1000)); Y = rng.random((rng.poisson(box.prod()), 4)) * box; flat = Ripple('tt1', 0., 1, Lz)
    cb = F.Combi(Y, flat, box); cx = attach_vertices(Cx(cb)); g0 = F.Geo(cb, Y, flat, risky=np.zeros(cb.N, bool)); tl = tri_links(cx, g0); print('flat', np.abs(holo_R(tl, g0)).max(), len(tl[0]))
    for ch, e in (('conf1_cos1', 1e-3), ('conf1_cos2', 1e-3), ('tt1_cos1', 1e-3)):
        m = met203(ch, e, Lz); X = m.remap(Y); g = F.Geo(cb, X, m); Rh = holo_R(tri_links(cx, g), g); Rm = metR(ch, m, X, e, Lz)
        print(ch, 'holo mean %.3e rms %.3e | metric rms %.3e | slope %s corr %s' % (Rh.mean(), np.sqrt((Rh ** 2).mean()), np.sqrt((Rm ** 2).mean()), (Rh @ Rm) / (Rm @ Rm) if Rm.std() else '-', np.corrcoef(Rh, Rm)[0, 1] if Rm.std() else '-'))


if __name__ == '__main__':
    {'gate': gate, 'quick': gate_quick}[sys.argv[1]]() if sys.argv[1] in ('gate', 'quick') else run(float(sys.argv[2]), float(sys.argv[3]))
