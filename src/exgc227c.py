"""EX-GC227 Stage C: the EX-GC202 Wilson fermion with the doubler term made Lichnerowicz-consistent.  CVM, our construction.
Wilson term of exgc137b: (r/2) sum_links star (psi_i - U psi_j)  ~  (r a/2) (nabla* nabla), with a_i = sum_j star l^2 / sum_j star l (local link-length weight).
The square of the Dirac operator is nabla* nabla + R/4 (Lichnerowicz), so the identity-respecting term adds (r/8) a_i R_i V_i psi-bar psi at each point.
R_i = scalar curvature of the imposed ripple metric at the point (NOT from the network's own deficit angles; disclosed).
For the TT ripple R is second order in the amplitude, so the change of d2 ln det K is exactly (r/8) sum_i a_i V_i d2R_i tr_spin (K0^-1)_ii.
Also recorded, paired on the same network: plain Wilson d2 ln det(D+m) (exact dense), GC203 scalar.  Checked against a direct finite difference (gate).
python src/exgc227c.py gate | run <stop core-h> <reserve>"""
import os
os.environ.setdefault('GC202_DL', '3e-4')
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import json, platform, sys, time
from multiprocessing import Pool
import numpy as np, scipy.sparse as sp
from exgc203 import B, DL, F, N, Path, Ripple, lnw, metric
import exgc203
OUT = Path(__file__).resolve().parents[1] / ('results/EX-GC227/stageC_r%s' % os.environ.get('GC227_R', '1.0')); BOX = np.array([4., 4., 8., 4.]); MASS = 0.6; R_W = float(os.environ.get('GC227_R', 1.0)); CHS = ['tt1_uni', 'tt1_cos1', 'tt1_sin1']
exgc203.MASS = (MASS,)


def ricci_scalar(met, X, h=2e-3):
    """scalar curvature of met at points X (metric depends on x2 only for the ripples; general finite-difference formula)"""
    X = np.atleast_2d(X); d = X.shape[1]
    def Gam(Y): return met.Gamma(Y)                                       # [n, lam, mu, nu]
    G0 = Gam(X); dG = np.zeros((len(X), d) + G0.shape[1:])
    for a in range(d):
        dx = np.zeros(d); dx[a] = h; dG[:, a] = (Gam(X + dx) - Gam(X - dx)) / (2 * h)   # dG[n, a, lam, mu, nu] = d_a Gamma^lam_mu nu
    # R_mn = d_l G^l_mn - d_n G^l_ml + G^l_ls G^s_mn - G^l_ns G^s_ml
    t1 = np.einsum('nllmo->nmo', dG); t2 = np.einsum('nolml->nmo', dG); t3 = np.einsum('nlls,nsmo->nmo', G0, G0); t4 = np.einsum('nlos,nsml->nmo', G0, G0)
    Ric = t1 - t2 + t3 - t4; gi = np.linalg.inv(met.g(X)); return np.einsum('nmo,nmo->n', gi, Ric)


def d2R(ch, X, Lz, e=1e-2):
    a = ricci_scalar(metric(ch, e, Lz), X); b = ricci_scalar(metric(ch, -e, Lz), X); c = ricci_scalar(metric(ch, 0., Lz), X); return (a + b - 2 * c) / e ** 2


def wilson(g, extra=None):
    K = g.operator(MASS, R_W)
    if extra is not None: K = K + sp.diags(np.repeat(extra, 4).astype(complex))
    return float(np.linalg.slogdet(K.toarray())[1] - 4 * np.log(g.V).sum())


def alen(g):
    num = np.zeros(g.N); den = np.zeros(g.N)
    for a in (g.i, g.j): np.add.at(num, a, g.star * g.l ** 2); np.add.at(den, a, g.star * g.l)
    return num / den


def network(seed, box=BOX, dl=DL, log=lambda *a: None, check=False):
    t0 = time.process_time(); Lz = float(box[2]); rng = np.random.default_rng(seed); Y = rng.random((rng.poisson(box.prod()), 4)) * box
    flat = Ripple('tt1', 0., 1, Lz); cb = F.Combi(Y, flat, box); g0 = F.Geo(cb, Y, flat, risky=np.zeros(cb.N, bool))
    K0 = g0.operator(MASS, R_W).toarray(); Kinv = np.linalg.inv(K0); trS = np.real(np.einsum('nss->n', Kinv.reshape(cb.N, 4, cb.N, 4).transpose(0, 2, 1, 3)[np.arange(cb.N), np.arange(cb.N)]))
    a = alen(g0); w0 = wilson(g0); s0 = lnw(g0); out = dict(seed=int(seed), N=cb.N, incomplete=int(cb.incomplete), box=box.tolist(), dl=dl, mass=MASS, r=R_W, mean_a=float(a.mean()), mean_trS_over_V=float((trS).mean()), d2={}, risky={})
    for ch in CHS:
        G = [F.Geo(cb, (M := metric(ch, e, Lz)).remap(Y), M) for e in (dl, -dl)]; wp, wm = wilson(G[0]), wilson(G[1]); sp_, sm = lnw(G[0]), lnw(G[1])
        rr = d2R(ch, Y, Lz) if ch != 'tt1_uni' else np.zeros(cb.N); shift_local = float((R_W / 8) * np.sum(a * g0.V * rr * trS)); shift_mean = float((R_W / 8) * a.mean() * np.sum(g0.V * rr * trS))
        out['d2'][ch] = dict(wilson=(wp + wm - 2 * w0) / dl ** 2, scalar=float((sp_[0] + sm[0] - 2 * s0[0]) / dl ** 2), shift_local=shift_local, shift_mean_a=shift_mean, sum_V_d2R=float(np.sum(g0.V * rr)))
        if check and ch != 'tt1_uni':                                   # direct finite difference with the term built into the operator at +-dl
            ext = lambda g, M, e: (R_W / 8) * alen(g) * g.V * 0.5 * e ** 2 * d2R(ch, M.remap(Y), Lz)   # R(e) = e^2/2 d2R + O(e^4); direct FD of R at 3e-4 is noise-limited (~30% pointwise)
            Ms = [metric(ch, e, Lz) for e in (dl, -dl)]; lp, lm_ = wilson(G[0], ext(G[0], Ms[0], dl)), wilson(G[1], ext(G[1], Ms[1], -dl)); out['d2'][ch]['lich_direct'] = (lp + lm_ - 2 * w0) / dl ** 2
        out['risky'][ch] = [G[0].nrisky, G[1].nrisky]; log(ch, '%.0f s' % (time.process_time() - t0))
    out['cpu_s'] = time.process_time() - t0; return out


def seed_of(s): return int(np.random.SeedSequence([20261228, 2273, s]).generate_state(1)[0])


def job(s):
    r = network(seed_of(s), check=(s < 2)); r.update(s=s, meta=dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__)); return r


def run(stop, res, nmax=400):
    W = int(os.environ.get('MODELG_WORKERS', 4)); (OUT / 'records').mkdir(parents=True, exist_ok=True); f = lambda s: OUT / 'records' / f's{s:03d}.json'
    todo = [s for s in range(nmax) if not f(s).exists()]; used = sum(json.loads(p.read_text())['cpu_s'] for p in (OUT / 'records').glob('s*.json')) / 3600; go = []
    with Pool(W, maxtasksperchild=4) as p:
        while todo or go:
            while todo and len(go) < W and used + (len(go) + 1) * res <= stop: go.append(p.apply_async(job, (todo.pop(0),)))
            if not go: break
            time.sleep(1)
            for q in [q for q in go if q.ready()]: r = q.get(); f(r['s']).write_text(json.dumps(r) + '\n'); used += r['cpu_s'] / 3600; go.remove(q); print('done', r['s'], 'used %.3f core-h' % used, flush=True)


def gate():
    Lz = 8.; z = np.zeros((400, 4)); z[:, 2] = np.linspace(0, Lz, 400, endpoint=False)
    k = 2 * np.pi / Lz; o = dict(note='R check: tt1 is TT, so R is second order; sum over a uniform grid of d2R(cos) + d2R(sin) = mean, compared with the second variation of the integrated R')
    o['R_first_order_max'] = float(np.abs((ricci_scalar(metric('tt1_cos1', 1e-3, Lz), z) - ricci_scalar(metric('tt1_cos1', -1e-3, Lz), z)) / 2e-3).max())
    o['mean_d2R_cos_plus_sin_over_k2'] = float((d2R('tt1_cos1', z, Lz) + d2R('tt1_sin1', z, Lz)).mean() / k ** 2)
    t = time.process_time(); r = network(seed_of(1000), check=True, log=lambda *a: print(*a, flush=True)); o['network'] = r; o['cpu_s'] = time.process_time() - t
    (OUT.parent / 'stageC_gate.json').write_text(json.dumps(o, indent=1) + '\n'); print(json.dumps({k_: v for k_, v in o.items() if k_ != 'network'}), json.dumps(r['d2'], indent=1))


if __name__ == '__main__':
    gate() if sys.argv[1] == 'gate' else run(float(sys.argv[2]), float(sys.argv[3]))
