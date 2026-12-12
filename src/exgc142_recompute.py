"""EX-GC142 separate recomputation path (does not import exgc142 or exgc87).
R1: full 3D real-space build (explicit link and plaquette indexing, no transverse Fourier blocks) at L = 8:
    Pi_ren for j = 1, 2, both rules, against the driver's block-route rows (dev8 records).
R2: eps1 from the analytic flat spectrum, (1/L^3) sum_p |khat(p)| (two polarisations x 1/2), against each record.
R3: K refitted from the saved rows by explicit least squares (Vandermonde solve), against the driver's fit.
  python src/exgc142_recompute.py"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import json, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; REC = Path(os.environ.get('GC142_REC', ROOT / 'results/EX-GC142/records'))


def full_E0(L, N, rule):
    idx = lambda x, y, z: ((x % L) * L + (y % L)) * L + (z % L)
    nl = 3 * L ** 3; link = lambda mu, x, y, z: mu * L ** 3 + idx(x, y, z)
    C = np.zeros((nl, nl)); a = np.zeros(nl); b = np.zeros(nl)
    rate_x = lambda x: np.sqrt(N[x % L] * N[(x + 1) % L]) if rule == 'G' else 0.5 * (N[x % L] + N[(x + 1) % L])
    e = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for mu in range(3):
                    a[link(mu, x, y, z)] = (rate_x(x) if mu == 0 else N[x]) ** 2
                for p, (mu, nu) in enumerate([(0, 1), (2, 0), (1, 2)]):     # plaquette in the mu-nu plane at site
                    r = p * L ** 3 + idx(x, y, z)
                    em, en = e[mu], e[nu]
                    C[r, link(mu, x, y, z)] += 1; C[r, link(nu, x + em[0], y + em[1], z + em[2])] += 1
                    C[r, link(mu, x + en[0], y + en[1], z + en[2])] -= 1; C[r, link(nu, x, y, z)] -= 1
                    spans = 0 in (mu, nu)
                    b[r] = (rate_x(x) if spans else N[x]) ** 2
    sa = np.sqrt(a); M = (sa[:, None] * (C.T @ (b[:, None] * C))) * sa[None, :]
    w2 = np.linalg.eigvalsh(M); n0 = L ** 3 + 2                                # gradients (L^3 - 1) + 3 harmonics
    w = np.sqrt(np.clip(w2, 0, None)); w[:n0] = 0; return 0.5 * w.sum()


def full_Pi(L, j, rule, EPS=(0.01, 0.02)):
    x = np.arange(L); c = np.cos(2 * np.pi * j * x / L); sd = (c ** 2).sum() * L * L
    e0 = full_E0(L, np.ones(L), rule); v = [(full_E0(L, 1 + e * c, rule) + full_E0(L, 1 - e * c, rule) - 2 * e0) / e ** 2 / sd for e in EPS]
    return (4 * v[0] - v[1]) / 3 - 2 * e0 / L ** 3


def eps1_analytic(L):
    s = 4 * np.sin(np.pi * np.arange(L) / L) ** 2
    kh = np.sqrt(s[:, None, None] + s[None, :, None] + s[None, None, :]); return float(kh.sum() / L ** 3)


def main():
    out = dict(R1={}, R2={}, R3={})
    for rule in 'GA':
        d = json.loads((REC / f'dev8_L8_{rule}.json').read_text())
        for jj in (1, 2):
            fp = full_Pi(8, jj, rule); bp = d['rows'][jj - 1]['Pi_ren']
            out['R1'][f'{rule}_j{jj}'] = dict(full=fp, block=bp, abs_diff=abs(fp - bp))
    for f in sorted(REC.glob('*.json')):
        d = json.loads(f.read_text())
        if 'rows' not in d: continue
        L = d['job'][1]; out['R2'][f.stem] = dict(saved=d['eps1'], analytic=eps1_analytic(L), rel=abs(d['eps1'] / eps1_analytic(L) - 1))
        kh = np.array([r['khat2'] for r in d['rows'][:3]]); Pr = np.array([r['Pi_ren'] for r in d['rows'][:3]])
        V = np.stack([np.ones(3), kh, kh ** 2], 1); c = np.linalg.solve(V, Pr)
        out['R3'][f.stem] = dict(K=float(c[1]), K_driver=d['fit']['K'], abs_diff=abs(c[1] - d['fit']['K']))
    (REC.parent / 'EX-GC142_recompute.json').write_text(json.dumps(out, indent=1, default=float) + '\n')
    print(json.dumps(out, indent=1, default=float))


if __name__ == '__main__':
    main()
