"""EX-GC80 (exploratory): is 79's R_inf(4) = 0.994 from knot preparation, finite size, the field box or field strength?
Plan: spec/EX-GC80_plan.md. Reuses exgc79's measurement unchanged (identical-matter t = 0 force, light step).

  A  tightening: continue each 79 rest knot's optimizer from its saved state (stage 1: +300 iterations, stage 2: +600,
     stage 3: +1200 only where the stage rule asks), then the three pair jobs (rest, mov4, mov3) at d = 9.6, Lm = 12.
  B  separations at h = 0.15 with the stage-2 knot: d = 8.4, 9.6, 12.0 in one box (Lm = 13.2), field box 16.2.
  C  field box 21.0 at d = 12.0, and G = 0.005 at d = 9.6 (Lm = 13.2), h = 0.15, stage-2 knot.
Reference matter model, not Model Gc. Our construction; not LaViolette's Model G and not Chain Theory.

  python src/exgc80.py knot <h> <stage>          python src/exgc80.py force <part> <h> <stage> <job> <d> <Lm> <LF> <G>
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[k] = '1'
import hashlib, json, sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc75 as X
import exgc79 as M

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'results/EX-GC80'; RAW = ROOT / 'local_raw/EX-GC80'
EXTRA = {1: 300, 2: 600, 3: 1200}                       # iterations added at each stage (cumulative 600, 1200, 2400)


def knot_path(h, stage):
    return (ROOT / f'local_raw/EX-GC79/rest_B1_h{h:g}_L7.2.npy') if stage == 0 else RAW / f'rest_B1_h{h:g}_L7.2_s{stage}.npy'


def knot_meta(h, stage):
    return (ROOT / f'results/EX-GC79/rest_h{h:g}.json') if stage == 0 else OUT / f'knot_h{h:g}_s{stage}.json'


def knot(h, stage):
    """stage 0 = 79's knot (SHA-checked). Stage k continues stage k-1's state with EXTRA[k] more L-BFGS iterations."""
    G = M.ref.Grid(h, M.L_R); p, meta = knot_path(h, stage), knot_meta(h, stage)
    if p.exists() and meta.exists():
        info = json.loads(meta.read_text()); assert hashlib.sha256(p.read_bytes()).hexdigest() == info['sha256']
        return G, np.load(p), info
    assert stage > 0, 'stage-0 knot missing'
    _, q, prev = knot(h, stage - 1)
    X.load(); X.e1.load(); X.e1.H = h; X.a2.evaluate = lambda G_, s, mode=0: X.e1.evaluate(G_, s)
    q, info = X.a2.optimize(G, q, 0, EXTRA[stage]); RAW.mkdir(parents=True, exist_ok=True); np.save(p, q)
    info.update(h=h, L=M.L_R, stage=stage, from_sha=prev['sha256'], cumulative_iterations=300 + sum(EXTRA[s] for s in range(1, stage + 1)),
                sha256=hashlib.sha256(p.read_bytes()).hexdigest(), Q_over_E_flat=2 * info['E4'] / info['E'])
    OUT.mkdir(parents=True, exist_ok=True); meta.write_text(json.dumps(info, indent=1, default=float) + '\n'); return G, q, info


def force(part, h, stage, job, d, Lm, LF, Gn):
    M.rest_knot = lambda h_: knot(h_, stage)
    M.L_F = LF; X.KAPPA = 4 * np.pi * Gn
    M.OUT = OUT / f'{part}_s{stage}_LF{LF:g}_G{Gn:g}'
    return M.run(h, job, d, Lm)


if __name__ == '__main__':
    a = sys.argv[1:]
    if a[0] == 'knot':
        knot(float(a[1]), int(a[2]))
    else:
        force(a[1], float(a[2]), int(a[3]), a[4], float(a[5]), float(a[6]), float(a[7]), float(a[8]))
