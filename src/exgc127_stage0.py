"""EX-GC127 Stage 0 (desk check, post hoc on existing records; no new compute): uniform cost of a volume-preserving
clock-vs-space deformation in the CVM spinor + PV vacuum (GC118 design A), from the GC124 (s = 1/2, L 28) uniform-invariant
records (the s = 1 physical-flavour xx/xxyy records were never made). Hypercubic uniform form: a sum h_mm^2 + b sum_{m!=n} h_mm h_nn + c sum_{m!=n} h_mn^2.
Clock-vs-space with number = volume: h = diag(1, 1, 1, -3)/sqrt(12) (space, space, space, time) -> cost (a - b) per unit
norm, the same irrep as the TT + polarisation. Check of t <-> x symmetry: lapse_uni (h = diag(-2,-2,-2,2)) = 16 a.
CVM, our construction.   python src/exgc127_stage0.py
"""
import json
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; k6 = lambda v: round(v, 6)
PHYS = (0.1, 0.2, 0.3); PV = (0.4, 0.5, 0.6); MU1 = 0.1


def load(study):
    return {(r['kind'], k6(r['m']), r['L'], k6(r['Q']), r['label']): r['resp']['Pi']
            for r in (json.loads(p.read_text()) for p in (ROOT / f'results/{study}/records').glob('*.json'))}


def weights():
    A = np.array([[m ** k for m in PV] for k in (0, 2, 4)]); b = -np.array([sum(f ** k for f in PHYS) for k in (0, 2, 4)])
    return [(m, 1.0) for m in PHYS] + list(zip(PV, np.linalg.solve(A, b)))


def one(R, s, L, tim_label='tim'):
    a = b = c = lap = F0 = 0.0; q = 0.1 * MU1 * s; qh = 4 * np.sin(q / 2) ** 2
    for m0, w in weights():
        m = m0 * s; g = lambda kind, Q, lab: R[(kind, k6(m), L, k6(Q), lab)]
        xx, xxyy, xy = (g('uni', 0, k) for k in ('xx', 'xxyy', 'xy'))
        a += w * xx; b += w * (xxyy - 2 * xx) / 2; c += w * xy / 2; lap += w * g('lapse', 0, 'uni')
        F0 += w * (g(tim_label, q, 'xy') - xy) / 2 / qh
    mu = MU1 * s; m_of = lambda v: float(np.sqrt(abs(v) / F0) / mu)
    return dict(s=s, L=L, a=a, b=b, c=c, a_minus_b=a - b, lapse_uni=lap, sixteen_a=16 * a,
                tx_symmetry_rel=abs(lap / (16 * a) - 1), F0=F0,
                clock_vs_space=dict(sign='tachyonic' if a - b < 0 else 'normal', m_over_mu=m_of(a - b)),
                cross_xy=dict(sign='tachyonic' if c < 0 else 'normal', m_over_mu=m_of(c)))


if __name__ == '__main__':
    out = {}
    R124 = load('EX-GC124'); out['s=1/2 L28 (GC124)'] = one(R124, 0.5, 28)
    for k, v in out.items(): print(k, json.dumps(v, indent=1) if isinstance(v, dict) else v)
    (ROOT / 'results/EX-GC127/EX-GC127_stage0.json').write_text(json.dumps(out, indent=1))
