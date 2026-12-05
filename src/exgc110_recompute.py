"""EX-GC110 separate recompute (shares only the raw records with the scorer).
Rebuilds balanced K_N by explicit supertrace sums over flavour records (masses read from the records, weights from
STr 1 = STr M^2 = 0 solved afresh), extrapolates K_N geometrically from the last three grids, and computes the
forecast decay rates d(a) from the complex roots of u - a sin u = i m. -> EX-GC110_recompute.json.
Our construction; not LaViolette's Model G and not Chain Theory."""
import json, math
from pathlib import Path
import numpy as np
from scipy.optimize import fsolve
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC110'
recs = [json.loads(p.read_text()) for p in sorted((OUT / 'records').glob('*.json'))]


def weights(ms):
    """Solve n1 + n2 + nb = 0, n1 m1^2 + n2 m2^2 + nb mb^2 = 0 with n1 = n2 = 1 (two fermions, one boson multiplet)."""
    m1, m2, mb = ms; nb = -(m1 ** 2 + m2 ** 2) / mb ** 2; assert abs(2 + nb) < 1e-9; return (1, 1, nb)


def find(m, L, a, q):
    for r in recs:
        if abs(r['m'] - m) < 1e-9 and r['L'] == L and abs(r['a'] - a) < 1e-12 and abs(r['q'] - q) < 1e-12: return r


def KN(ms, L, a, q):
    tot = 0.0
    for m, w in zip(ms, weights(ms)):
        rx = find(m, L, a, q); ru = find(m, L, a, 0.02)
        if rx is None or ru is None: return None
        tot += w * (rx['x']['Pi'] - ru['uni']['Pi'])
    return tot / q ** 2


def droot(a, m):
    best = 9.0
    for x0 in np.linspace(0, math.pi, 41):
        for y0 in np.linspace(0.01, 2, 30):
            g = lambda z: complex(*z) - a * np.sin(complex(*z)) - 1j * m
            s, _, ier, _ = fsolve(lambda z: [g(z).real, g(z).imag], [x0, y0], full_output=1)
            if ier == 1 and abs(g(s)) < 1e-12 and -1e-9 <= s[0] <= math.pi + 1e-9 and s[1] > 1e-9: best = min(best, s[1])
    return best


mu = 0.05
SP = dict(A=(mu, 3 * mu, math.sqrt(5) * mu), B=(mu, 2 * mu, math.sqrt(2.5) * mu))
out = dict(KN={}, extrap={}, d_forecast={})
for s, ms in SP.items():
    for a in (0.8, 0.9, 0.95):
        seq = [(L, KN(ms, L, a, 0.02)) for L in (20, 24, 28, 32)]; seq = [(L, k) for L, k in seq if k is not None]
        out['KN'][f'{s}_a{a:g}'] = seq
        if len(seq) >= 3:
            (_, k1), (_, k2), (_, k3) = seq[-3:]; r = (k3 - k2) / (k2 - k1)
            out['extrap'][f'{s}_a{a:g}'] = dict(ratio=r, limit=k3 + (k3 - k2) * r / (1 - r) if abs(r) < 1 else None)
    out['KN'][f'{s}_a0.9_q0.01'] = [(L, KN(ms, L, 0.9, 0.01)) for L in (24, 28, 32)]
    out['d_forecast'][s] = {f'{a:g}': min(droot(a, m) for m in ms) for a in (0.8, 0.9, 0.95)}
(OUT / 'EX-GC110_recompute.json').write_text(json.dumps(out, indent=1) + '\n')
print(json.dumps(out, indent=1))
