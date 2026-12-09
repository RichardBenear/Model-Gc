"""EX-GC130 separate recompute (frozen before production).
 (1) Re-sums the raw records with PV weights re-solved from the masses (STr M^0 = M^2 = M^4 = 0, physical weights 1)
     and the yardstick from the GC129 records by an independent loop; recomputes every scored ratio.
 (2) Route check: one rotation configuration (rot_zx, A 0.6, Lz 16, Lt 6) by slogdet instead of eigenvalues.
 (3) Part B route check: K_T(0) from the momentum formula vs a small planar run with constant b (Lz 8, Lt 6).
Shared dependencies: the raw records and the engine (exgc130 / exgc129 / exgc127s2).
Plan: spec/EX-GC130_plan.md. CVM, our construction.      python src/exgc130_recompute.py"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC130'


def weights(ms):
    ms = np.asarray(ms); A = np.array([ms[3:] ** p for p in (0, 2, 4)]); rhs = -np.array([(ms[:3] ** p).sum() for p in (0, 2, 4)])
    return np.r_[np.ones(3), np.linalg.lstsq(A, rhs, rcond=None)[0]]


def resum():
    recs = []
    for d in (OUT / 'records', ROOT / 'results/EX-GC129/posthoc_Lt14/records', ROOT / 'results/EX-GC129/records'):
        for p in d.glob('*.json'):
            r = json.loads(p.read_text()); r['src'] = d.name if d.name != 'records' else d.parent.name; recs.append(r)
    def T(src, kind, lab, A, lt):
        for r in recs:
            if r['src'] == src and r['kind'] == kind and r['label'] == lab and abs(r['A'] - A) < 1e-12 and r['Lt'] == lt:
                w = weights(r['masses']); return sum(wi * Wi for wi, Wi in zip(w, r['W']))
        raise KeyError((src, kind, lab, A, lt))
    def tt(src, A, lt):
        N = 64 * lt ** 3; c = (np.arange(64) + 0.5) * 2 * np.pi / 64
        u = sum(T(src, 'uni', 'tt', abs(A * np.sin(x)), lt) for x in c) / 64
        return (T(src, 'cfg', 'tt', A, lt) - u) / N
    o = {}; B = 0.01
    for d in ('z', 'x'):
        N = 64 * 12 ** 3
        k0 = (T('EX-GC130', 'uni', f'tor_{d}', B, 12) - T('EX-GC130', 'uni', 'flat', 0.0, 12)) / N / (B ** 2 / 2)
        kq = (T('EX-GC130', 'cfg', f'tor_{d}', B, 12) - T('EX-GC130', 'cfg', 'flat', 0.0, 12)) / N / (B ** 2 / 4)
        o[f'K0_{d}'] = k0; o[f'Kq_over_K0_{d}'] = kq / k0
    N = 64 * 14 ** 3; fl = T('EX-GC130', 'cfg', 'flat', 0.0, 14)
    for A in (0.05, 0.6):
        t = tt('posthoc_Lt14', A, 14)
        for p in ('zx', 'xy'): o[f'R_{p}_{A}'] = (T('EX-GC130', 'cfg', f'rot_{p}', A, 14) - fl) / N / t
    o['A3_ratio'] = (T('EX-GC130', 'cfg', 'ttxy', 0.05, 14) - T('EX-GC130', 'cfg', 'tt', 0.05, 14)) / N / tt('posthoc_Lt14', 0.05, 14)
    return o


def routes():
    import exgc130 as M, exgc127s2 as E
    t0 = time.process_time(); fl = M.FL; o = {}
    g, C = M.config('rot_zx', 0.6, 16); f = [np.eye(4)] * 16; _, Cf = M.config('flat', 0.0, 16)
    a = M.W_planar(g, 6, fl, C) - M.W_planar(f, 6, fl, Cf); b = M.W_planar(g, 6, fl, C, route='slog') - M.W_planar(f, 6, fl, Cf, route='slog')
    w = np.array([x for _, x in fl], float); o['rot_eig_vs_slogdet_rel'] = abs(np.dot(w, a) / np.dot(w, b) - 1)
    bv = np.eye(4)[0] * 0.01; f8 = [np.eye(4)] * 8; _, Cf8 = M.config('flat', 0.0, 8)
    p = M.W_planar(f8, 6, fl, M.cellops(f8, bs=[bv] * 8)) - M.W_planar(f8, 6, fl, Cf8)
    u = M.W_uniform_b(bv, 8, 6, fl) - M.W_uniform_b(np.zeros(4), 8, 6, fl)
    o['K0_planar_vs_momentum_rel'] = abs(np.dot(w, p) / np.dot(w, u) - 1); o['cpu_s'] = time.process_time() - t0
    return o


if __name__ == '__main__':
    r = dict(resum=resum(), routes=routes())
    s = json.loads((OUT / 'EX-GC130_results.json').read_text())
    ref = dict(K0_z=s['B']['z']['K0'], K0_x=s['B']['x']['K0'], Kq_over_K0_z=s['B']['z']['Kq_over_K0'], Kq_over_K0_x=s['B']['x']['Kq_over_K0'],
               A3_ratio=s['A']['A3_ratio'], **{f'R_{k}': v for k, v in s['A']['R'].items()})
    r['max_rel_diff_vs_scorer'] = max(abs(r['resum'][k] / ref[k] - 1) for k in ref)
    r['abs_diff_vs_scorer'] = {k: abs(r['resum'][k] - ref[k]) for k in ref}
    (OUT / 'EX-GC130_recompute.json').write_text(json.dumps(r, indent=1, default=float)); print(json.dumps(r, indent=1, default=float))
