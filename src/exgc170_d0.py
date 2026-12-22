"""EX-GC170 Stage D0: the ring/twist vacuum with no regulators (light field only). Our construction.

Plan: spec/EX-GC170_plan.md, section 7 (frozen before any D0 record). Reuses the GC166/167/168 engines with the
field list replaced by the light field (weight +1, M = 0; no Pauli-Villars fields, no pairing).
  python src/exgc170_d0.py A n     V and Z tables + vacuum check, ring n   -> results/EX-GC170/d0_tables_n{n}.json
  python src/exgc170_d0.py S n     bag searches, ring n                    -> results/EX-GC170/d0_search_n{n}.json
  python src/exgc170_d0.py G       gates G1-G3                              -> results/EX-GC170/d0_gates.json
"""
import os
for k in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys, time, platform
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc164 as E4
import exgc165 as E5
import exgc166 as X
import exgc167 as P
import exgc168 as E8

ROOT = Path(__file__).resolve().parents[1]
D = ROOT / 'results/EX-GC170'
D.mkdir(parents=True, exist_ok=True)
LIGHT = [(1.0, 0.0)]
X.fields = lambda Ms=None: LIGHT          # every GC166 engine call (V_curve, Z_of, Slab) now sees the light field only
RHO_EFF = E8.RHO_EFF16                    # 0.868, GC167 exact-slab x curvature factor (measured with PV): reading
BOUND = 1e-3
THZ = np.pi * np.array([1, 7 / 8, 3 / 4, 5 / 8, 1 / 2, 3 / 8, 1 / 4, 1 / 8, 1 / 16, 1 / 32, 1 / 64])


def meta():
    return dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__,
                fields='light only (weight 1, M 0)', t=X.T)


def table_file(n):
    return D / f'd0_tables_n{n}.json'


def tables(n):
    A = json.loads(table_file(n).read_text())
    rows = sorted(A['Z'], key=lambda r: r['theta'])
    return CubicSpline([r['theta'] for r in rows], [r['Z'] for r in rows]), CubicSpline(A['thetaV'], A['V'])


P.tables = tables                          # the GC167 Bag reads its tables through this


def vacuum(n):
    A = json.loads(table_file(n).read_text())
    Zs, Vs = tables(n)
    V, th = np.array(A['V']), np.array(A['thetaV'])
    Zpi = next(r['Z'] for r in A['Z'] if abs(r['theta'] - np.pi) < 1e-12)
    return dict(V0_minus_Vpi=float(V[0] - V[-1]), V2_pi=float(Vs(np.pi, 2)), Z_pi=float(Zpi),
                Z_min=float(min(r['Z'] for r in A['Z'])), argmin_theta_over_pi=float(th[np.argmin(V)] / np.pi),
                ok=bool(V[0] - V[-1] > 0 and Vs(np.pi, 2) > 0 and Zpi > 0 and np.argmin(V) == len(V) - 1))


def stage_A(n):
    t0 = time.process_time()
    G = E5.Grid(128, 32)
    out = meta(); out.update(n=n, Z=[])
    for th in THZ:
        p0, z, Z = X.Z_of(G, n, th)
        out['Z'].append(dict(theta=float(th), Pi0=p0, zq=z, Z=Z))
    thV = np.linspace(0, np.pi, 257)
    out['thetaV'] = thV.tolist()
    out['V'] = X.V_curve(n, thV, E5.grid4()).tolist()
    out['cpu_s'] = time.process_time() - t0
    table_file(n).write_text(json.dumps(out, indent=1))
    print(n, vacuum(n), round(out['cpu_s'], 1), flush=True)


def search(b, N, rho):
    o = b.optimize(E8.fermi_start(b, N, rho), N, rho)
    o.update(N=N, rho=rho, B=1 - o['ratio'], bound=bool(o['ratio'] < 1 - BOUND), shape=P.shape_info(o['vals']),
             clamped=bool(o['vals'][0] <= P.TH_MIN + 1e-6))
    return o


def stage_S(n):
    t0 = time.process_time()
    out = meta(); out.update(n=n, vacuum=vacuum(n), rows=[])
    if out['vacuum']['ok']:
        b = P.Bag(n)
        out['m_inf'] = b.minf
        o = search(b, 8, RHO_EFF); out['rows'].append(o)
        print(n, 8, round(RHO_EFF, 4), round(o['ratio'], 6), o['shape']['R_half'], flush=True)
        if o['bound']:                                     # frozen job order (plan section 7)
            o1 = search(b, 8, 1.0); out['rows'].append(o1)
            print(n, 8, 1.0, round(o1['ratio'], 6), flush=True)
            rho4 = 1.0 if o1['bound'] else RHO_EFF
            o4 = search(b, 4, rho4); out['rows'].append(o4)
            print(n, 4, rho4, round(o4['ratio'], 6), flush=True)
    out['cpu_s'] = time.process_time() - t0
    (D / f'd0_search_n{n}.json').write_text(json.dumps(out, indent=1))


def stage_G():
    t0 = time.process_time()
    out = meta(); out.update(G1=[], G2=[], G3=[])
    S, W = E4.nodes3(64)
    for n in (4, 6, 8, 10, 12, 14, 16, 18, 20, 24):           # G1: explicit mode sum (GC164 main path)
        v0 = E4.V_field(S, W, 'W', 0.0, X.T, n, 0.0)
        vp = E4.V_field(S, W, 'W', 0.0, X.T, n, np.pi)
        A = json.loads(table_file(n).read_text())
        d_tab = A['V'][0] - A['V'][-1]
        out['G1'].append(dict(n=n, explicit=v0 - vp, table=d_tab, rel=abs(d_tab / (v0 - vp) - 1)))
    g4 = E5.grid4()
    for n in (4, 12, 24):
        A = json.loads(table_file(n).read_text())
        for th in (np.pi, np.pi / 2):                          # G2: Pi(0) vs V'' (finite differences)
            h = 2e-3
            ths = [th - h, th, th + h]
            V = X.V_curve(n, ths, g4, subtract_pi=False)
            vpp = (V[0] - 2 * V[1] + V[2]) / h ** 2
            p0 = next(r['Pi0'] for r in A['Z'] if abs(r['theta'] - th) < 1e-12)
            out['G2'].append(dict(n=n, theta=th, Pi0=p0, Vpp=vpp, rel=abs(vpp / p0 - 1)))
        Z1 = next(r['Z'] for r in A['Z'] if abs(r['theta'] - np.pi) < 1e-12)   # G3: quadrature
        Z2 = X.Z_of(E5.Grid(192, 48), n, np.pi)[2]
        out['G3'].append(dict(n=n, Z128=Z1, Z192=Z2, rel=abs(Z1 / Z2 - 1)))
    out['cpu_s'] = time.process_time() - t0
    (D / 'd0_gates.json').write_text(json.dumps(out, indent=1))
    print(json.dumps({k: out[k] for k in ('G1', 'G2', 'G3')}, indent=0)[:3000], round(out['cpu_s'], 1))


if __name__ == '__main__':
    if sys.argv[1] == 'G':
        stage_G()
    else:
        {'A': stage_A, 'S': stage_S}[sys.argv[1]](int(sys.argv[2]))
