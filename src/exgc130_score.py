"""EX-GC130 scorer (frozen before production). Reads results/EX-GC130/records and the GC129 TT yardstick records.
Plan: spec/EX-GC130_plan.md. CVM, our construction.      python src/exgc130_score.py"""
import json, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC130'; G129 = ROOT / 'results/EX-GC129'
LZ = 64; B = 0.01; KCONT = 0.028722699923005347; QH2 = 4 * np.sin(np.pi / LZ) ** 2


def load(d):
    return {(r['kind'], r['label'], round(r['A'], 12), r['Lt']): r for r in (json.loads(p.read_text()) for p in Path(d).glob('*.json'))}


def tot(r): return float(np.dot(r['weights'], r['W']))


def dW129(rec, A, lt):
    """GC129 LNO cost per site of the TT wave (same definition as exgc129.dW)."""
    N = LZ * lt ** 3; fs = A * np.sin(2 * np.pi * (np.arange(LZ) + 0.5) / LZ)
    us = [tot(rec[('uni', 'tt', round(abs(float(f)), 12), lt)]) for f in fs]
    return (tot(rec[('cfg', 'tt', A, lt)]) - sum(us) / LZ) / N


def score():
    r = load(OUT / 'records'); r14 = load(G129 / 'posthoc_Lt14/records'); r12 = load(G129 / 'records')
    out = {}
    # Part B
    N = LZ * 12 ** 3; KB = {}
    for d in ('z', 'x'):
        k0 = 2 * (tot(r[('uni', f'tor_{d}', B, 12)]) - tot(r[('uni', 'flat', 0.0, 12)])) / (N * B ** 2)
        kq = 4 * (tot(r[('cfg', f'tor_{d}', B, 12)]) - tot(r[('cfg', 'flat', 0.0, 12)])) / (N * B ** 2)
        KB[d] = dict(K0=k0, Kq=kq, K0_over_cont=k0 / KCONT, Kq_over_K0=kq / k0, range=float(np.sqrt(abs(kq / k0 - 1) / QH2)))
    out['B'] = KB
    out['B1'] = all(v['K0'] > 0 for v in KB.values())
    out['B2'] = all(abs(v['K0_over_cont'] - 1) <= 0.30 for v in KB.values())
    out['B3'] = all(abs(v['Kq_over_K0'] - 1) <= 0.10 for v in KB.values())
    # Part A (Lt 14), yardstick GC129 posthoc Lt 14 TT LNO costs
    N = LZ * 14 ** 3; flat = tot(r[('cfg', 'flat', 0.0, 14)]); TT = {A: dW129(r14, A, 14) for A in (0.05, 0.6)}
    R = {f'{p}_{A}': (tot(r[('cfg', f'rot_{p}', A, 14)]) - flat) / N / TT[A] for p in ('zx', 'xy') for A in (0.05, 0.6)}
    out['A'] = dict(TT_LNO=TT, R=R)
    out['A1'] = abs(R['zx_0.05']) <= 0.05 and abs(R['xy_0.05']) <= 0.05
    out['A2'] = abs(R['zx_0.6'] - R['zx_0.05']) <= 0.02 and abs(R['xy_0.6'] - R['xy_0.05']) <= 0.02
    a3 = (tot(r[('cfg', 'ttxy', 0.05, 14)]) - tot(r[('cfg', 'tt', 0.05, 14)])) / N / TT[0.05]
    out['A']['A3_ratio'] = a3; out['A3'] = abs(a3) <= 0.05
    # reported
    out['A']['tt_own_vs_GC129_Lt14_W_rel'] = abs(tot(r[('cfg', 'tt', 0.05, 14)]) / tot(r14[('cfg', 'tt', 0.05, 14)]) - 1)
    N12 = LZ * 12 ** 3
    out['A']['R_zx_0.05_Lt12'] = (tot(r[('cfg', 'rot_zx', 0.05, 12)]) - tot(r[('cfg', 'flat', 0.0, 12)])) / N12 / dW129(r12, 0.05, 12)
    out['B_anisotropy_K0_z_over_x'] = KB['z']['K0'] / KB['x']['K0']
    out['per_flavour'] = {f"{k[0]}_{k[1]}_{k[2]}_Lt{k[3]}": v['W'] for k, v in r.items()}
    out['cpu_h'] = sum(v['cpu_s'] for v in r.values()) / 3600
    return out


if __name__ == '__main__':
    s = score(); (OUT / 'EX-GC130_results.json').write_text(json.dumps(s, indent=1, default=float))
    print(json.dumps({k: v for k, v in s.items() if k != 'per_flavour'}, indent=1, default=float))
