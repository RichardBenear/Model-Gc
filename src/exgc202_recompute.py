"""EX-GC202 separate check: re-reads the raw records with its own bookkeeping.  Instead of forming cos + sin - uniform and extrapolating network by network, one weighted
least-squares fit to the network means of all channels: shear channel = u/2 - k^2 V/2 (a0 + a1 k^2 + a2 k^4), uniform = u, size channel = 6 k^2 V (b0 + b1 k^2 + b2 k^4);
errors by bootstrap over networks.  Also (all code separate) the Einstein integrals of both ripples by finite differences.  python src/exgc202_recompute.py"""
import json, glob, math
from pathlib import Path
import numpy as np
R = Path(__file__).resolve().parents[1] / 'results/EX-GC202'; rec = [json.load(open(p)) for p in sorted(glob.glob(str(R / 'records/s*.json')))]; rec = [r for r in rec if r['incomplete'] == 0]
Lz = rec[0]['L'][2]; V = math.prod(rec[0]['L']); names = [c for c in rec[0]['ch']]; A = np.zeros((len(names), 7))
for i, c in enumerate(names):
    if c == 'tt1_uni': A[i, 6] = 1; continue
    k2 = (2 * math.pi * int(c[-1]) / Lz) ** 2; b = 0 if c.startswith('tt1') else 3; f = -k2 * V / 2 if b == 0 else 6 * k2 * V; A[i, b:b + 3] = f, f * k2, f * k2 ** 2
    if b == 0: A[i, 6] = .5
def ein(kind, n, e=1e-3, M=4000):                       # integral of sqrt(g) R per unit volume by finite differences, metric diag or 2x2 block, second derivative in e
    k = 2 * math.pi * n / Lz; z = np.arange(M) * Lz / M; c = np.cos(k * z); D = lambda f: (np.roll(f, -1, -1) - np.roll(f, 1, -1)) / (2 * Lz / M)
    def act(q):
        if kind == 'conf1': s = q * c; s = s - np.log(np.mean(np.exp(4 * s))) / 4; return np.mean(6 * np.exp(2 * s) * D(s) ** 2)
        a = np.sqrt(1 + (q * c) ** 2); g = np.array([[a, q * c], [q * c, a]]).transpose(2, 0, 1); h = D(g.transpose(1, 2, 0)).transpose(2, 0, 1); gi = np.linalg.inv(g); m = gi @ h; return np.mean((np.trace(m, axis1=1, axis2=2) ** 2 - np.trace(m @ m, axis1=1, axis2=2)) / 4)
    return (act(e) + act(-e) - 2 * act(0)) / e ** 2 / k ** 2
out = {'einstein/k2 (shear, size)': [[ein(q, n) for n in (1, 2, 3)] for q in ('tt1', 'conf1')], 'networks': len(rec)}; rng = np.random.default_rng(1); S = json.loads((R / 'EX-GC202_score.json').read_text())
for j, (m, r) in enumerate(rec[0]['combos']):
    for op, g in (('D+m', lambda c: c['d2_lndetK'][j] - c['d2_4lnV']), ('K', lambda c: c['d2_lndetK'][j]), ('cells', lambda c: -c['d2_4lnV'])):
        Y = np.array([[g(o['ch'][c]) for c in names] for o in rec]); w = np.array([1. if c.startswith('conf') else 1. for c in names]); fit = lambda y: np.linalg.lstsq(A * w[:, None], y * w, rcond=None)[0]
        p = fit(Y.mean(0)); B = np.array([fit(Y[rng.integers(0, len(Y), len(Y))].mean(0)) for _ in range(4000)]); s = S[f'r={r} {op}']['3pt']
        out[f'r={r} {op}'] = dict(shear=[p[0], B[:, 0].std()], size=[p[3], B[:, 3].std()], ratio=[p[3] / p[0], B[:, 3].std() / abs(p[0])], score_shear_size=[s['shear'][0], s['size'][0]])
(R / 'EX-GC202_recompute.json').write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1))
