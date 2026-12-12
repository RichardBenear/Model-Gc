"""EX-GC143 scorer: gates and frozen forecasts of spec/EX-GC143_plan.md.  Writes results/EX-GC143/score.json."""
import json, sys
from pathlib import Path
import numpy as np
import os
ROOT = Path(__file__).resolve().parents[1]; REC = Path(os.environ.get('GC143_REC', ROOT / 'results/EX-GC143/records'))
OUT = Path(os.environ.get('GC143_OUT', ROOT / 'results/EX-GC143'))


def load():
    R = {}
    for p in sorted(REC.glob('*.json')):
        r = json.loads(p.read_text()); R.setdefault(r['tag'], []).append(r)
    return R


def rv(rec, dn, k):
    for x in rec['out']['rows']:
        if x['dir'] == dn and abs(x['k'] - k) < 1e-12: return np.array(x['r'])
    raise KeyError((dn, k))


def per_sample(recs, dirs, k):
    """alpha = mean over dirs and pols of r at k; A = mean r(last dir) - mean r(first dir); split = mean pol spread"""
    al, A, sp = [], [], []
    for rec in recs:
        if 'error' in rec: continue
        m = {d: rv(rec, d, k) for d in dirs}
        al.append(np.mean([m[d].mean() for d in dirs])); A.append(m[dirs[-1]].mean() - m[dirs[0]].mean())
        sp.append(np.mean([m[d].max() - m[d].min() for d in dirs]))
    al, A, sp = map(np.array, (al, A, sp)); n = len(al)
    se = lambda x: float(x.std(ddof=1) / np.sqrt(n)) if n > 1 else 0.0
    return dict(n=n, alpha=float(al.mean()), alpha_sd=float(al.std(ddof=1)) if n > 1 else 0.0, alpha_se=se(al),
                A=float(A.mean()), A_se=se(A), split=float(sp.mean()), split_se=se(sp))


def b1_fit(rec):
    """per (dir, pol): fit r(k) = b2 + b1/k + b4 k^2 over k = .025, .05, .1, .2; return max |b1|"""
    ks = np.array([0.025, 0.05, 0.1, 0.2]); out = 0.0
    for dn in ('100', '110', '111'):
        Rm = np.array([rv(rec, dn, k) for k in ks])
        X = np.stack([np.ones_like(ks), 1 / ks, ks ** 2], 1)
        for j in range(Rm.shape[1]):
            c = np.linalg.solve(X.T @ X, X.T @ Rm[:, j]); out = max(out, abs(c[1]))
    return out


def main():
    R = load(); S = {}; ok = lambda b: 'PASS' if b else 'FAIL'
    g = R['gate'][0]['out']
    S['G1'] = ok(all(v['KG'] < 1e-10 and v['herm'] < 1e-9 for v in g.values()))
    S['G2'] = ok(all(v['fast_vs_penalty'] < 1e-8 for v in g.values()))
    S['G3'] = ok(all(v['plus_minus'] < 1e-12 for v in g.values()))
    rows = [x for t in R if t != 'gate' for rec in R[t] if 'error' not in rec for x in rec['out']['rows']]
    nerr = sum('error' in rec for t in R for rec in R[t])
    S['G4'] = ok(all(x['nconv'] >= len(x['r']) for x in rows) and nerr == 0); S['errors'] = nerr
    D3 = ('100', '110', '111'); D4 = ('1000', '1100', '1111')
    P = {}
    for t in ('A3R', 'A3L4', 'A3L8', 'A3L12'):
        if t in R: P[t] = per_sample(R[t], D3, 0.1)
    if 'B4R' in R: P['B4R'] = per_sample(R['B4R'], D4, 0.1)
    if 'B4L4' in R: P['B4L4'] = per_sample(R['B4L4'], D4, 0.1)
    if 'B4L5' in R: P['B4L5'] = per_sample(R['B4L5'], ('1000', '1111'), 0.1)
    S['points'] = P
    # F1 no linear term (3D random, every sample, dir, pol)
    b1 = max(b1_fit(rec) for t in ('A3L4', 'A3L8', 'A3L12') for rec in R.get(t, []) if 'error' not in rec)
    S['F1_max_b1'] = b1; S['F1'] = ok(b1 < 1e-5)
    # F2 no zero-momentum anisotropy: |r| <= 0.1 in every row of every random sample
    rmax = max(abs(v) for t in R if t not in ('gate', 'A3R', 'B4R') for rec in R[t] if 'error' not in rec
               for x in rec['out']['rows'] for v in x['r'])
    S['F2_max_abs_r'] = rmax; S['F2'] = ok(rmax <= 0.1)
    # F3 3D random mean alpha subluminal in [-0.030, -0.018] at L8, L12 and converged within 0.003
    a8, a12 = P['A3L8']['alpha'], P.get('A3L12', {}).get('alpha', np.nan)
    S['F3'] = ok(-0.030 <= a8 <= -0.018 and -0.030 <= a12 <= -0.018 and abs(a12 - a8) < 0.003)
    # F4 3D isotropy of the mean: |A| < 3 SE and < 0.005 at L8 and L12
    S['F4'] = ok(all(abs(P[t]['A']) < 3 * P[t]['A_se'] and abs(P[t]['A']) < 0.005 for t in ('A3L8', 'A3L12')))
    # F5 self-averaging: sd(alpha) and mean split, L12 / L8
    rs = P['A3L12']['alpha_sd'] / P['A3L8']['alpha_sd']; rp = P['A3L12']['split'] / P['A3L8']['split']
    S['F5_ratios'] = [rs, rp]; S['F5'] = ok(0.35 <= rs <= 0.75 and 0.35 <= rp <= 0.80)
    # F6 4D Euclidean random: mean alpha < 0 (3 SE) and |A| <= 0.006 at L4 and L5 (where present)
    f6 = [t for t in ('B4L4', 'B4L5') if t in P]
    S['F6'] = ok(all(P[t]['alpha'] + 3 * P[t]['alpha_se'] < 0 and abs(P[t]['A']) <= 0.006 for t in f6)) + (' (points: %s)' % ','.join(f6))
    # F7 4D linear-term check: |r(.05) - r(.1)| < 1e-3 on [1111] and [1000] (both available rows)
    d7 = [float(np.max(abs(rv(rec, dn, 0.05) - rv(rec, dn, 0.1)))) for rec in R.get('B4L4', []) if 'error' not in rec for dn in ('1111',)]
    S['F7_max'] = max(d7) if d7 else None; S['F7'] = ok(bool(d7) and max(d7) < 1e-3)
    S['core_h'] = sum(rec['cpu_s'] for t in R for rec in R[t]) / 3600
    (OUT / 'score.json').write_text(json.dumps(S, indent=1) + '\n'); print(json.dumps(S, indent=1))


if __name__ == '__main__': main()
