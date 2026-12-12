"""EX-GC140 separate recompute path (adapted from EX-GC138's; engine exgc139; the lattice log-dets are rebuilt on
Linux from the seeds, so (a) also checks the Windows records): (a) dense slogdet for lattice records, (b) continuum k = 0 target by the 3D
image sum (Bessel K_3/2 closed form), (c) curvature integrals from sympy (symbolic R, Ric) + quad, (d) fits by
normal equations.  -> results/EX-GC140/EX-GC140_recompute.json"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import json, sys
from pathlib import Path
import numpy as np, sympy as sy
from scipy.integrate import quad
from scipy.linalg import sqrtm
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import exgc137 as A, exgc137b as B, exgc139 as N, exgc140_score as S
OUT = ROOT / 'results/EX-GC140'; REC = OUT / 'records'; PV = S.PV; E = S.E


def image_F(Bm, m, R=40):
    """finite-size part of ln|det(D + m)|, 2-component Dirac, 3D, AP in all directions, torus basis Bm (columns)."""
    V = abs(np.linalg.det(Bm)); r = np.arange(-R, R + 1); W = np.array(np.meshgrid(r, r, r, indexing='ij')).reshape(3, -1).T
    W = W[np.any(W != 0, axis=1)]; chi = (-1.0) ** (W.sum(1) % 2); a = np.sum((W @ Bm.T) ** 2, 1) / 4; x = 2 * m * np.sqrt(a)
    I = 2 * (m * m / a) ** 0.75 * np.sqrt(np.pi / (2 * x)) * np.exp(-x) * (1 + 1 / x)
    return float(-V * (4 * np.pi) ** -1.5 * np.sum(chi * I))


def sym_integrals(kind, eps, L, n):
    z = sy.symbols('z', real=True); k = 2 * sy.pi * n / L; c = sy.cos(k * z); X = sy.symbols('x0 x1 x2', real=True)
    if kind == 'tt1':
        a = sy.sqrt(1 + (eps * c) ** 2); g = sy.Matrix([[a, eps * c, 0], [eps * c, a, 0], [0, 0, 1]])
    else:
        I0 = float(np.i0(3 * eps)); sig = eps * c - sy.log(I0) / 3; g = sy.exp(2 * sig) * sy.eye(3)
    g = g.subs(z, X[2]); gi = g.inv(); Gam = [[[sum(gi[l, s] * (sy.diff(g[s, m], X[nn]) + sy.diff(g[s, nn], X[m]) - sy.diff(g[m, nn], X[s])) for s in range(3)) / 2 for nn in range(3)] for m in range(3)] for l in range(3)]
    def Riem(r, s_, m, nn):
        return sy.diff(Gam[r][nn][s_], X[m]) - sy.diff(Gam[r][m][s_], X[nn]) + sum(Gam[r][m][l] * Gam[l][nn][s_] - Gam[r][nn][l] * Gam[l][m][s_] for l in range(3))
    Ric = sy.Matrix(3, 3, lambda s_, nn: sum(Riem(r, s_, r, nn) for r in range(3)))
    Rs = sum(gi[a_, b_] * Ric[a_, b_] for a_ in range(3) for b_ in range(3)); Ricup = gi * Ric * gi
    Ric2 = sum(Ricup[a_, b_] * Ric[a_, b_] for a_ in range(3) for b_ in range(3)); sg = sy.sqrt(g.det())
    fs = [sy.lambdify(X[2], sg * Rs, 'numpy'), sy.lambdify(X[2], sg * Rs ** 2, 'numpy'), sy.lambdify(X[2], sg * Ric2, 'numpy')]
    return {nm: float(L ** 2 * quad(fn, 0, L, limit=400, epsabs=1e-12, epsrel=1e-11)[0]) for nm, fn in zip(('I_R', 'I_R2', 'I_Ric2'), fs)}


def main():
    res = dict(logdet=[], cont_k0={}, geo=[], fit={})
    for (L, n, s) in ((12, 1, 0), (16, 1, 0)):
        p = REC / f'lat_L{L}_n{n}_{s:04d}.json'
        if not p.exists(): continue
        r = json.loads(p.read_text())['out']; rng = np.random.default_rng(140000000 + 1000 * L + 10 * n + s); X = rng.random((rng.poisson(L ** 3), 3)) * L
        met = B.Metric('tt1', eps=E, L=L, d=3, n=n); C = N.Curved(met.remap(X), met, L)
        for m in (0.3, 1.2): res['logdet'].append(dict(L=L, m=m, diff=abs(A.logdet_dense(C.operator(m)) - r[f'tt1_{E}']['F'][str(m)])))
    # k = 0 continuum: constant tt1 metric = torus basis L * sqrt(g)
    a = np.sqrt(1 + E * E); g = np.array([[a, E, 0], [E, a, 0], [0, 0, 1]]); Bm = 12 * np.real(sqrtm(g)); B0 = 12 * np.eye(3)
    gm = np.array([[a, -E, 0], [-E, a, 0], [0, 0, 1]]); Bmm = 12 * np.real(sqrtm(gm))
    img = sum(c * (0.5 * (image_F(Bm, m) + image_F(Bmm, m)) - image_F(B0, m)) for m, c in PV)
    sc = json.loads((OUT / 'EX-GC140_results.json').read_text()); res['cont_k0'] = dict(image=img, spectral=sc['points']['L12_n0_tt1']['T'])
    for key, P in sc['points'].items():
        I = {nm: 0.5 * (sym_integrals(P['ch'], E, P['L'], P['n'])[nm] + sym_integrals(P['ch'], -E, P['L'], P['n'])[nm]) for nm in ('I_R', 'I_R2', 'I_Ric2')} if P['n'] else {'I_R': 0.0, 'I_R2': 0.0, 'I_Ric2': 0.0}
        res['geo'].append(dict(point=key, maxdiff=max(abs(I[k] - P['I'][k]) for k in I)))
    # (e) point means re-derived from raw records by a separate loop (PV sum written out, no shared helpers)
    import glob
    for key, P in sc['points'].items():
        vals = []
        for p in sorted(glob.glob(str(REC / f"lat_L{P['L']}_n{P['n']}_*.json"))):
            o = json.loads(open(p).read())['out']
            if any(v['inc'] for v in o.values()): continue
            Fp, Fm, F0 = o[f"{P['ch']}_0.5"]['F'], o[f"{P['ch']}_-0.5"]['F'], o['0']['F']
            vals.append(sum(c * (0.5 * (Fp[str(m)] + Fm[str(m)]) - F0[str(m)]) for m, c in PV))
        res.setdefault('means', []).append(dict(point=key, n=len(vals), mean=float(np.mean(vals)), scorer=P['lat'], diff=abs(float(np.mean(vals)) - P['lat'])))
    rows = [sc['points'][f'L{L}_n{n}_{c}'] for L, n, c in S.SCORED]
    y = np.array([r['D'] for r in rows]); s_ = np.array([r['sigma'] for r in rows]); Xm = np.array([[r['I'][c] for c in ('I_R', 'I_R2', 'I_Ric2')] for r in rows])
    Wm = np.diag(1 / s_ ** 2); beta = np.linalg.solve(Xm.T @ Wm @ Xm, Xm.T @ Wm @ y); ch = float(((y - Xm @ beta) / s_) @ ((y - Xm @ beta) / s_))
    res['fit'] = dict(beta=beta.tolist(), chi2=ch, scorer_chi2=sc['fit3']['chi2'])
    (OUT / 'EX-GC140_recompute.json').write_text(json.dumps(res, indent=1)); print(json.dumps(res, indent=1))


if __name__ == '__main__':
    main()
