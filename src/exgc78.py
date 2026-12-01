"""EX-GC78 (exploratory): the t = 0 pair force with an identical-matter control. Plan: spec/EX-GC78_plan.md.

Per job (spacing h, label): 76's start (product-ansatz pair, self-consistent co-moving fields, analytic faces), no
relaxation. The exact t = 0 dPy/dt of the lower knot (77B's +-dt RK4 steps) is taken twice on the SAME matter state
(p, v): once with the self-consistent fields, once with flat fields (N = 1, beta = 0, kappa = 0). The difference is the
gravitational force. Reference matter model, not Model Gc. Our construction; not LaViolette's Model G and not Chain Theory.

  python src/exgc78.py <h> <job>       h = 0.2 | 0.15; job = rest | mov4 | mov3
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[k] = '1'
import hashlib, json, sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc75 as X
import exgc77 as E

ROOT = Path(__file__).resolve().parents[1]
OUT = Path(os.environ.get('EXGC78_OUT', ROOT / 'results/EX-GC78'))
JOBS = {'rest': (0.0, 4.0), 'mov4': (E.U, 4.0), 'mov3': (E.U, 3.0)}
DTS = (0.01, 0.005)
# h = 0.15: the cloud has 75's rebuild of the rest knot, the PC has 26E2's (deviation D1 of 77); accept either, record which
E.REST[0.15] = (None, ['local_raw/EX-GC75/rest_B1_h0.15_L7.npy', 'local_raw/EX-GC26E2/rest_B1_h0.15_L7.npy'])
SHAS = {0.15: {json.loads((ROOT / 'results/EX-GC75/rest_h0.15.json').read_text())['sha256']: 'EX-GC75 rebuild',
               json.loads((ROOT / 'results/EX-GC26E2/static_B1.json').read_text())['sha256']: 'EX-GC26E2'}}


def rest_state(h):
    if h != 0.15:
        return E._rest77(h)
    for c in E.REST[0.15][1]:
        p = ROOT / c
        if p.exists():
            s = hashlib.sha256(p.read_bytes()).hexdigest()
            if s in SHAS[0.15]:
                return E.ref.Grid(h, 7.0), np.load(p), f'{c} ({SHAS[0.15][s]})'
    raise SystemExit('no SHA-checked h = 0.15 rest state')


E._rest77 = E.rest_state; E.rest_state = rest_state


def run(h, job):
    u, lam = JOBS[job]; tag = f'h{h:g}_{job}'; t0 = time.process_time(); tw = time.time()
    G, p, v, yb, src = E.pair_state(h, u, 0.0); F = X.Fields(G, LF=E.L_F); FC = E.Faces(F, yb)
    fl, Qb, Jb, res = E.solve_fields(G, F, FC, p, v, u, X.KAPPA, lam, 0.0)
    sha = hashlib.sha256(p.tobytes() + v.tobytes()).hexdigest()
    on = {str(dt): E.force0(G, F, [p.copy(), v.copy()] + fl, X.KAPPA, lam, dt) for dt in DTS}
    off = {str(dt): E.force0(G, F, [p.copy(), v.copy()] + E.no_fields(F), 0.0, lam, dt) for dt in DTS}
    assert hashlib.sha256(p.tobytes() + v.tobytes()).hexdigest() == sha
    res = dict(h=h, job=job, u=u, kappa=X.KAPPA, lam=lam, d=2 * yb, rest_source=src, n_matter=G.n, n_field=F.nf,
               charges=dict(Q=Qb, J=Jb), residuals=res, matter_sha=sha, F_on=on, F_off=off,
               F_grav={k: on[k] - off[k] for k in on}, cpu_s=time.process_time() - t0, wall_s=time.time() - tw,
               platform=dict(python=sys.version.split()[0], numpy=np.__version__))
    OUT.mkdir(parents=True, exist_ok=True); (OUT / f'{tag}.json').write_text(json.dumps(res, indent=1) + '\n')
    print(tag, json.dumps({k: res[k] for k in ('F_on', 'F_off', 'F_grav', 'cpu_s')}), flush=True); return res


if __name__ == '__main__':
    run(float(sys.argv[1]), sys.argv[2])
