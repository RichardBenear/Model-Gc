"""EX-GC129 Stage 0 (exploratory, paper check): Einstein-Hilbert (EH) targets for the planar families of the plan.
Euclidean metric g = diag(exp(f(z) s_mu)) in the engine's index order (z, x, y, t) with f = A sin z, or the pure-gauge
shear (y -> y + s(z)). Computes the period average of -sqrt(g) R per A^2 (total derivatives average to zero), so the
ratios to the TT family and the amplitude dependence are exact EH forecasts. No lattice, no data.
Plan: spec/EX-GC129_plan.md. CVM, our construction.      python src/exgc129_stage0.py
"""
import json
from pathlib import Path
import numpy as np, sympy as sp

ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC129'
X = sp.symbols('z x y t', real=True); A = sp.symbols('A', real=True); R3 = sp.Rational(1, 3)
FAM = {'TT': (0, 1, -1, 0), 'CN': (-1, 0, 0, 1), 'CI': (-R3, -R3, -R3, 1), 'NI': (1, -R3, -R3, -R3)}
AMPS = (0.05, 0.3, 0.6)


def ricci_scalar(g):
    n = 4; gi = g.inv()
    Gam = [[[sum(gi[l, s] * (sp.diff(g[s, m], X[k]) + sp.diff(g[s, k], X[m]) - sp.diff(g[m, k], X[s])) for s in range(n)) / 2
             for k in range(n)] for m in range(n)] for l in range(n)]
    R = 0
    for m in range(n):
        for k in range(n):
            Rmk = sum(sp.diff(Gam[l][m][k], X[l]) - sp.diff(Gam[l][m][l], X[k])
                      + sum(Gam[l][l][s] * Gam[s][m][k] - Gam[l][k][s] * Gam[s][m][l] for s in range(n)) for l in range(n))
            R += gi[m, k] * Rmk
    return sp.simplify(R)


def main():
    f = A * sp.sin(X[0]); zz = np.linspace(0, 2 * np.pi, 8001)[:-1]; out = dict(per_A2={}, ratio_to_TT={}, nonlinear={})
    for k, s in FAM.items():
        g = sp.diag(*[sp.exp(f * si) for si in s]); dens = sp.lambdify((X[0], A), -sp.sqrt(g.det()) * ricci_scalar(g), 'numpy')
        out['per_A2'][k] = {str(a): float(np.mean(dens(zz, a)) / a ** 2) for a in AMPS}
    for k in FAM:
        out['ratio_to_TT'][k] = out['per_A2'][k]['0.05'] / out['per_A2']['TT']['0.05']
        b = out['per_A2'][k]['0.05']
        out['nonlinear'][k] = {str(a): (out['per_A2'][k][str(a)] / b if abs(b) > 1e-12 else None) for a in AMPS}
    s = sp.Function('s')(X[0]); fp = sp.diff(s, X[0]); g = sp.eye(4); g[0, 0] = 1 + fp ** 2; g[0, 2] = g[2, 0] = fp
    out['shear_ricci_scalar'] = str(ricci_scalar(g))
    # linear static solve with the EH quadratic form (basis CN, CI; NI = CI - 4/3 CN), source J on h_tt
    k11, k22, kn = out['ratio_to_TT']['CN'], out['ratio_to_TT']['CI'], out['ratio_to_TT']['NI']
    k12 = (k22 + 16 / 9 * k11 - kn) * 3 / 8; K = np.array([[k11, k12], [k12, k22]]); a, b = np.linalg.solve(K, -np.ones(2))
    v = a * np.array([1, -1, 0]) + b * np.array([1, -R3, -R3], float)
    out['EH_static'] = dict(k12=k12, h=dict(tt=v[0], nn=v[1], pp=v[2]), r_G=-v[0], gamma=-v[2] / v[0], nn_over_tt=v[1] / v[0],
                            det_K=float(np.linalg.det(K)))
    OUT.mkdir(parents=True, exist_ok=True); (OUT / 'EX-GC129_stage0.json').write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps(out, indent=1, default=float))


if __name__ == '__main__':
    main()
