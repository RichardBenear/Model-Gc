"""EX-GC170 options 2 and 4 (spec/EX-GC170_plan.md section 8). Our construction.
T2: cells around each hinge of Poisson-Delaunay complexes (3D edges, 4D triangles), flat deficits, and a triangulated
    S^3 (convex hull of points on the sphere) with Regge deficit angles; implied ring masses.
T4: full light-field ring vacuum energy per 4D cell versus ring hop t (fixed n) and ring length n (fixed t).
-> results/EX-GC170/t2t4.json
"""
import os
for k in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys, time, platform
from itertools import combinations
from pathlib import Path
import numpy as np
from scipy.spatial import Delaunay, ConvexHull
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc164 as E4

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'results/EX-GC170/t2t4.json'
T = 0.5
rng = np.random.default_rng(20261222)


def grad_bary(P):
    """P: (k+1, k) simplex vertices in k dims -> gradients of the barycentric coordinates (k+1, k)."""
    A = (P[1:] - P[0]).T                     # k x k
    Ginv = np.linalg.inv(A)                  # rows: grad lambda_1..k
    return np.vstack([-Ginv.sum(0), Ginv])


def hinge_angles(simplices, X, hdim):
    """for every simplex and every hinge (hdim+1 vertices, codimension 2) in it: the interior dihedral angle there.
    returns dict hinge(tuple) -> [count, angle sum]."""
    acc = {}
    k = simplices.shape[1] - 1
    for s in simplices:
        Gb = grad_bary(X[s])
        for opp in combinations(range(k + 1), 2):          # the two vertices not in the hinge
            i, j = opp
            c = -(Gb[i] @ Gb[j]) / (np.linalg.norm(Gb[i]) * np.linalg.norm(Gb[j]))
            ang = np.arccos(np.clip(c, -1, 1))
            h = tuple(sorted(int(s[m]) for m in range(k + 1) if m not in opp))
            a = acc.get(h)
            if a is None:
                acc[h] = [1, ang]
            else:
                a[0] += 1; a[1] += ang
    return acc


def flat_sample(dim, npts):
    Lbox = npts ** (1 / dim)                                 # unit density
    X = rng.uniform(0, Lbox, size=(npts, dim))
    tri = Delaunay(X)
    acc = hinge_angles(tri.simplices, X, dim - 2)
    margin = 3.0                                             # mean spacings ~1 at unit density
    deep = np.all((X > margin) & (X < Lbox - margin), axis=1)
    keep = [(h, v) for h, v in acc.items() if all(deep[list(h)])]
    n = np.array([v[0] for _, v in keep]); eps = np.array([2 * np.pi - v[1] for _, v in keep])
    return dict(points=npts, box=Lbox, hinges=len(keep), n_mean=float(n.mean()), n_sd=float(n.std()),
                n_hist={int(a): int(b) for a, b in zip(*np.unique(n, return_counts=True))},
                eps_max_abs=float(np.abs(eps).max())), n


def sphere_sample(npts, r=1.0):
    Y = rng.normal(size=(npts, 4)); Y = r * Y / np.linalg.norm(Y, axis=1, keepdims=True)
    hull = ConvexHull(Y)
    acc = {}
    for s in hull.simplices:                                  # tetrahedra in R^4 -> own 3D coordinates
        P = Y[s]; B = (P[1:] - P[0]).T
        Q, _ = np.linalg.qr(B)
        P3 = (P - P[0]) @ Q
        Gb = grad_bary(P3)
        for i, j in combinations(range(4), 2):
            c = -(Gb[i] @ Gb[j]) / (np.linalg.norm(Gb[i]) * np.linalg.norm(Gb[j]))
            ang = np.arccos(np.clip(c, -1, 1))
            h = tuple(sorted(int(s[m]) for m in range(4) if m not in (i, j)))
            a = acc.setdefault(h, [0, 0.0]); a[0] += 1; a[1] += ang
    hs = list(acc)
    n = np.array([acc[h][0] for h in hs]); eps = np.array([2 * np.pi - acc[h][1] for h in hs])
    ell = np.array([np.linalg.norm(Y[a] - Y[b]) for a, b in hs])
    regge = float(np.sum(eps * ell))
    m0 = 2 * T * np.sin(np.pi / (2 * n))
    m = 2 * T * np.sin((np.pi - np.abs(eps) / 2) / (2 * n))
    return dict(points=npts, r=r, tetrahedra=len(hull.simplices), edges=len(hs), n_mean=float(n.mean()),
                n_sd=float(n.std()), eps_mean=float(eps.mean()), eps_sd=float(eps.std()),
                regge_sum=regge, regge_target=6 * np.pi ** 2 * r, regge_ratio=regge / (6 * np.pi ** 2 * r),
                sd_lnmass_from_n=float(np.std(np.log(m0))), sd_lnmass_from_eps=float(np.std(np.log(m) - np.log(m0))),
                mean_mass_shift=float(np.mean(m / m0 - 1)))


def t4():
    S, W = E4.nodes3(48)
    ts = np.exp(np.linspace(np.log(0.05), np.log(2.0), 40))
    Et = [12 * E4.V_field(S, W, 'W', 0.0, t, 12, np.pi) for t in ts]
    ns = list(range(2, 33))
    En = [n * E4.V_field(S, W, 'W', 0.0, T, n, np.pi) for n in ns]
    e = np.array(En) / np.array(ns)
    return dict(t=ts.tolist(), E_t_n12=Et, n=ns, E_n_t05=En, e_minus_e32=(e - e[-1]).tolist())


if __name__ == '__main__':
    t0 = time.process_time()
    out = dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__)
    out['flat3'], n3 = flat_sample(3, 20000); print('3D', {k: v for k, v in out['flat3'].items() if k != 'n_hist'}, flush=True)
    out['flat4'], n4 = flat_sample(4, 20000); print('4D', {k: v for k, v in out['flat4'].items() if k != 'n_hist'}, flush=True)
    out['flat4']['sd_lnmass_from_n'] = float(np.std(np.log(2 * T * np.sin(np.pi / (2 * n4)))))
    out['flat4']['mass_range'] = [float(2 * T * np.sin(np.pi / (2 * n4.max()))), float(2 * T * np.sin(np.pi / (2 * n4.min())))]
    out['S3'] = sphere_sample(4000); print('S3', out['S3'], flush=True)
    out['T4'] = t4()
    Et, En, de = np.array(out['T4']['E_t_n12']), np.array(out['T4']['E_n_t05']), np.array(out['T4']['e_minus_e32'])
    out['scores'] = {
        'T2-F1': dict(value=out['flat3']['n_mean'], pass_=abs(out['flat3']['n_mean'] - 5.2276) <= 0.05),
        'T2-F2': dict(value=out['flat4']['n_mean'], pass_=4.7 <= out['flat4']['n_mean'] <= 5.3),
        'T2-F3': dict(value=max(out['flat3']['eps_max_abs'], out['flat4']['eps_max_abs']),
                      pass_=max(out['flat3']['eps_max_abs'], out['flat4']['eps_max_abs']) <= 1e-9),
        'T2-F4': dict(value=out['S3']['regge_ratio'], eps_mean=out['S3']['eps_mean'],
                      pass_=abs(out['S3']['regge_ratio'] - 1) <= 0.03 and out['S3']['eps_mean'] > 0),
        'T2-F5': dict(value=out['S3']['sd_lnmass_from_n'] / out['S3']['sd_lnmass_from_eps'],
                      pass_=out['S3']['sd_lnmass_from_n'] >= 10 * out['S3']['sd_lnmass_from_eps']),
        'T4-F1': dict(pass_=bool(np.all(np.diff(Et) < 0)), argmin_t=float(out['T4']['t'][int(np.argmin(Et))])),
        'T4-F2': dict(pass_=bool(np.all(np.diff(En) < 0) or np.all(np.diff(En) > 0)), sign=float(np.sign(En[-1] - En[0]))),
        'T4-F3': dict(pass_=bool(np.all(de[:-1] < 0)), max=float(de[:-1].max())),
    }
    out['cpu_s'] = time.process_time() - t0
    OUT.write_text(json.dumps(out, indent=1, default=float))
    for k, v in out['scores'].items():
        print(k, v)
    print('cpu_s', out['cpu_s'])
