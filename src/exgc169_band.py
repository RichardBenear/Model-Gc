"""EX-GC169 Part C: does the ring-length band move with the regulator masses? PV set B x s.
python src/exgc169_band.py s n   -> results/EX-GC169/exgc169_band_s{s}_n{n}.json. Our construction."""
import os
for k in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys, time
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc165 as E5
import exgc166 as X
import exgc167 as P
import exgc168 as E8
from exgc166_stage import THZ

D = Path(__file__).resolve().parents[1] / 'results/EX-GC169'


def run(s, n):
    t0 = time.process_time()
    Ms = tuple(s * M for M in X.SET_B)
    thV = np.linspace(0, np.pi, 257)
    V = X.V_curve(n, thV, E5.grid4(), X.T, Ms)
    Vs = CubicSpline(thV, V)
    vac = dict(V0_minus_Vpi=float(V[0] - V[-1]), V2_pi=float(Vs(np.pi, 2)),
               argmin_theta_over_pi=float(thV[np.argmin(V)] / np.pi))
    out = dict(s=s, n=n, Ms=Ms, vacuum=vac, rows=[])
    ok = vac['V0_minus_Vpi'] > 0 and vac['V2_pi'] > 0 and np.argmin(V) == len(V) - 1
    if ok:
        G = E5.Grid(128, 32)
        Z = [X.Z_of(G, n, th, X.T, Ms)[2] for th in THZ]
        o = np.argsort(THZ)
        Zs = CubicSpline(THZ[o], np.array(Z)[o])
        out['Z'] = dict(theta=THZ.tolist(), Z=Z)
        vac['Z_pi'] = float(Zs(np.pi)); ok = vac['Z_pi'] > 0
        if ok:
            P.tables = lambda nn: (Zs, Vs)
            b = P.Bag(n)
            out['m_inf'] = b.minf
            for rho in (1.0, E8.RHO_EFF16):
                r = E8.search(b, 8, rho)
                out['rows'].append(r)
                print(s, n, rho, r['ratio'], r['shape']['R_half'], flush=True)
    out['vacuum_ok'] = bool(ok)
    out['cpu_s'] = time.process_time() - t0
    (D / f'exgc169_band_s{s}_n{n}.json').write_text(json.dumps(out, indent=1))
    print(s, n, vac, ok, out['cpu_s'], flush=True)


if __name__ == '__main__':
    run(float(sys.argv[1]), int(sys.argv[2]))
