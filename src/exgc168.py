"""EX-GC168: ring-length window of the trapped-fermion bag (rings 12-20). Our construction.
Plan: spec/EX-GC168_plan.md. Uses the EX-GC167 engine (free radial profile) with tables for any ring length.
  python src/exgc168.py A n      Z, V tables + vacuum checks for ring n  -> exgc168_tables_n{n}.json
  python src/exgc168.py S n      free-profile searches for ring n        -> exgc168_search_n{n}.json
  python src/exgc168.py X n      exact slab + re-optimization (bound n)  -> exgc168_slab_n{n}.json
"""
import os
for k in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys, time, platform
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc165 as E5
import exgc166 as X
import exgc167 as P

ROOT = Path(__file__).resolve().parents[1]
D = ROOT / 'results/EX-GC168'
RHO_EFF16, G16 = 0.8683919696751532, 0.9678408674649117
BOUND = 1e-3


def table_file(n):
    if n == 16:
        return ROOT / 'results/EX-GC166/exgc166_A.json'
    if n == 24:
        return ROOT / 'results/EX-GC167/exgc167_tables24.json'
    return D / f'exgc168_tables_n{n}.json'


def tables(n):
    A = json.loads(table_file(n).read_text())
    rows = sorted([r for r in A['Z'] if r['n'] == n], key=lambda r: r['theta'])
    return CubicSpline([r['theta'] for r in rows], [r['Z'] for r in rows]), CubicSpline(A['thetaV'], A['V'][str(n)])


P.tables = tables          # the GC167 Bag reads its tables through this


def meta():
    return dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__)


def vacuum(n):
    Zs, Vs = tables(n)
    A = json.loads(table_file(n).read_text())
    V = np.array(A['V'][str(n)]); th = np.array(A['thetaV'])
    return dict(V0_minus_Vpi=float(V[0] - V[-1]), V2_pi=float(Vs(np.pi, 2)), Z_pi=float(Zs(np.pi)),
                argmin_theta_over_pi=float(th[np.argmin(V)] / np.pi),
                ok=bool(V[0] - V[-1] > 0 and Vs(np.pi, 2) > 0 and Zs(np.pi) > 0 and np.argmin(V) == len(V) - 1))


def stage_A(n):
    from exgc166_stage import THZ
    t0 = time.process_time()
    G = E5.Grid(128, 32)
    out = meta(); out.update(t=X.T, set=X.SET_B, Z=[])
    for th in THZ:
        p0, z, Z = X.Z_of(G, n, th)
        out['Z'].append(dict(n=n, theta=float(th), Pi0=p0, zq=z, Z=Z))
    thV = np.linspace(0, np.pi, 257)
    out['thetaV'] = thV.tolist()
    out['V'] = {str(n): X.V_curve(n, thV, E5.grid4()).tolist()}
    out['cpu_s'] = time.process_time() - t0
    table_file(n).write_text(json.dumps(out, indent=1))
    print(n, vacuum(n), out['cpu_s'], flush=True)


def fermi_start(b, N, rho):
    best = None
    for w in (4, 6, 8, 10, 12, 14, 16):
        for thp in (0.0625, 0.125, 0.25, 0.375, 0.5):
            for R in (6, 8, 12, 16, 20, 24, 28, 32, 40):
                v = P.fermi_nodes(R, w, thp * np.pi)
                e = b.energy(v, N, rho) / (N * b.minf)
                if best is None or e < best[0]:
                    best = (e, v)
    return best[1]


def search(b, N, rho):
    o = b.optimize(fermi_start(b, N, rho), N, rho)
    o.update(N=N, rho=rho, B=1 - o['ratio'], bound=bool(o['ratio'] < 1 - BOUND), shape=P.shape_info(o['vals']))
    return o


def stage_S(n):
    t0 = time.process_time()
    out = meta(); out.update(n=n, vacuum=vacuum(n), rows=[])
    if out['vacuum']['ok']:
        b = P.Bag(n)
        out['m_inf'] = b.minf
        jobs = [(8, 1.0), (8, RHO_EFF16), (4, RHO_EFF16), (12, RHO_EFF16), (16, RHO_EFF16)]
        if n == 16:                # gate G1 only (N > 8 dropped: see the note, Pauli)
            jobs = [(8, 1.0), (8, RHO_EFF16)]
        for N, rho in jobs:
            o = search(b, N, rho)
            out['rows'].append(o)
            print(n, N, round(rho, 4), round(o['ratio'], 6), o['shape']['R_half'], flush=True)
    out['cpu_s'] = time.process_time() - t0
    (D / f'exgc168_search_n{n}.json').write_text(json.dumps(out, indent=1))


def stage_X(n):
    t0 = time.process_time()
    S = json.loads((D / f'exgc168_search_n{n}.json').read_text())
    row = next(r for r in S['rows'] if r['N'] == 8 and abs(r['rho'] - RHO_EFF16) < 1e-12)
    b = P.Bag(n)
    sl = P.slab_rho(n, row['vals'], 240, Vtab=np.pi * np.linspace(1 / 64, 1, 12))
    rho = sl['rho_pl'] * G16
    o = b.optimize(row['vals'], 8, rho)
    v = np.array(o['vals'])
    e_fd, e_sh = b.parts(v)[0], b.parts(v, solver='shoot')[0]
    out = meta(); out.update(n=n, slab={k: x for k, x in sl.items()}, rho=rho, B=1 - o['ratio'], ratio=o['ratio'],
                             vals=o['vals'], shape=P.shape_info(v), G2=abs(e_fd - e_sh) / e_sh)
    out['cpu_s'] = time.process_time() - t0
    (D / f'exgc168_slab_n{n}.json').write_text(json.dumps(out, indent=1))
    print(n, 'rho_pl', sl['rho_pl'], 'B', out['B'], out['shape'], 'G2', out['G2'], flush=True)


if __name__ == '__main__':
    {'A': stage_A, 'S': stage_S, 'X': stage_X}[sys.argv[1]](int(sys.argv[2]))
