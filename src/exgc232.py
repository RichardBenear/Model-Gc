"""EX-GC232 (EXPLORATORY; CVM is our construction): the fermion with no / weak Wilson term on the 4D random network.
(1) spectrum: effective species count N_net(L)/N_cont(L) of the massless naive Dirac operator, |lambda| < L, flat network, box 6^4, one antiperiodic axis (control: same code on a
    near-hypercubic grid with hypercubic stars, expect 16); (2) induced shear kappa at r = 0 and 0.25 with the EX-GC229 engine (shear channels only), paired with the scalar.
python src/exgc232.py spectrum | kappa <stop core-h> <reserve>"""
import os
os.environ.setdefault('GC202_DL', '3e-4')
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import json, platform, sys, time, itertools
from multiprocessing import Pool
import numpy as np
import exgc229 as E
from exgc203 import F, Ripple
OUT = E.Path(__file__).resolve().parents[1] / 'results/EX-GC232'; SBOX = np.array([6., 6., 6., 6.]); SPIN = (1, 1, 1, -1); LAMS = [0.4, 0.6, 0.8, 1.0, 1.2, 1.5]
KBOX = np.array([4., 4., 16., 4.]); KCH = ['tt1_uni', 'tt1_cos1', 'tt1_sin1', 'tt1_cos2', 'tt1_sin2']; RS = [0.0, 0.25]


def seed_of(s): return int(np.random.SeedSequence([20261228, 232, s]).generate_state(1)[0])


def cont_count(l):
    """continuum Dirac: 4 eigenvalues +-|p| (2 each) per allowed momentum in the box"""
    ks = [2 * np.pi * (np.arange(-20, 21) + (0.5 if s < 0 else 0)) / b for s, b in zip(SPIN, SBOX)]
    p2 = sum(np.meshgrid(*[k ** 2 for k in ks], indexing='ij')); return {str(l): int(4 * (p2 < l * l).sum())}


def spec(g):
    K = g.operator(0.0, 0.0).toarray(); s = np.repeat(g.V ** -0.5, 4); H = 1j * (s[:, None] * K * s[None, :])
    herm = float(np.abs(H - H.conj().T).max()); lam = np.linalg.eigvalsh(0.5 * (H + H.conj().T))
    return {str(l): int((np.abs(lam) < l).sum()) for l in LAMS}, herm, float(np.sort(np.abs(lam))[:6].max())


def spectrum():
    OUT.mkdir(parents=True, exist_ok=True); t0 = time.process_time(); o = dict(box=SBOX.tolist(), spin=SPIN, lams=LAMS, continuum={str(l): cont_count(l)[str(l)] for l in LAMS})
    flat = Ripple('tt1', 0., 1, SBOX[2])
    g_ = np.stack(np.meshgrid(*[np.arange(int(b)) for b in SBOX], indexing='ij'), -1).reshape(-1, 4) + 0.5; Y = g_ + 0.02 * (np.random.default_rng(5).random(g_.shape) - 0.5)
    cb = F.Combi(Y, flat, SBOX, spin=SPIN); g = F.Geo(cb, Y, flat, risky=np.zeros(cb.N, bool)); g.star = np.where(g.star > 0.1, 1.0, 0.0); g.V = np.ones(g.N)
    c, herm, _ = spec(g); o['hypercubic_control'] = dict(count=c, herm_err=herm); print('control', c, flush=True)
    o['nets'] = {}
    for s in (0, 1):
        rng = np.random.default_rng(seed_of(s)); Y = rng.random((rng.poisson(SBOX.prod()), 4)) * SBOX; cb = F.Combi(Y, flat, SBOX, spin=SPIN); g = F.Geo(cb, Y, flat, risky=np.zeros(cb.N, bool))
        c, herm, _ = spec(g); o['nets'][s] = dict(N=cb.N, incomplete=int(cb.incomplete), count=c, herm_err=herm); print(s, cb.N, c, flush=True)
    o['cpu_s'] = time.process_time() - t0; o['meta'] = dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__)
    (OUT / 'spectrum.json').write_text(json.dumps(o, indent=1) + '\n'); print(o['continuum'])


def wilson_sv():
    """singular values of the massless Wilson operator (V-symmetrised) on spectrum network 0 at r = 0, 0.25, 0.5, 1: count below each L (Wilson D is not normal)"""
    flat = Ripple('tt1', 0., 1, SBOX[2]); rng = np.random.default_rng(seed_of(0)); Y = rng.random((rng.poisson(SBOX.prod()), 4)) * SBOX; cb = F.Combi(Y, flat, SBOX, spin=SPIN)
    g = F.Geo(cb, Y, flat, risky=np.zeros(cb.N, bool)); s_ = np.repeat(g.V ** -0.5, 4); o = {}
    for r in (0.0, 0.25, 0.5, 1.0):
        K = g.operator(0.0, r).toarray(); sv = np.linalg.svd(s_[:, None] * K * s_[None, :], compute_uv=False); o[str(r)] = {str(l): int((sv < l).sum()) for l in LAMS}; print('r', r, o[str(r)], flush=True)
    d = json.loads((OUT / 'spectrum.json').read_text()); d['wilson_singular_net0'] = o; (OUT / 'spectrum.json').write_text(json.dumps(d, indent=1) + '\n')


def job(a):
    s, r = a; E.R_W = r; t = E.network(seed_of(100 + s), box=KBOX, chs=KCH); t.update(s=s, r=r, meta=dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__)); return t


def kappa(stop, res):
    W = int(os.environ.get('MODELG_WORKERS', 4)); (OUT / 'records').mkdir(parents=True, exist_ok=True); f = lambda s, r: OUT / 'records' / f'r{r}_s{s:02d}.json'
    todo = [(s, r) for s in range(3) for r in RS if not f(s, r).exists()]; used = 0.0; go = []
    with Pool(W, maxtasksperchild=1) as p:
        while todo or go:
            while todo and len(go) < W and used + (len(go) + 1) * res <= stop: go.append(p.apply_async(job, (todo.pop(0),)))
            if not go: break
            time.sleep(2)
            for q in [q for q in go if q.ready()]: t = q.get(); f(t['s'], t['r']).write_text(json.dumps(t) + '\n'); used += t['cpu_s'] / 3600; go.remove(q); print('done', t['s'], t['r'], 'used %.3f' % used, flush=True)


if __name__ == '__main__':
    {'spectrum': spectrum, 'sv': wilson_sv}[sys.argv[1]]() if sys.argv[1] in ('spectrum', 'sv') else kappa(float(sys.argv[2]), float(sys.argv[3]))
