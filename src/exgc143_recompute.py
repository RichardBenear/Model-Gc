"""EX-GC143 separate path: rebuild every 8th random sample of each point except B4L5 (and the regular references) and recompute
the photon eigenvalues with the gauge-penalty route (K + 50 Q, shift-invert at 0, exgc143.modes) instead of the
production shift-invert below k^2; then re-derive alpha and A per point with plain loops (not the scorer's helpers).
Shared dependencies with the production path: exgc143.build/operators (complex, Whitney masses, Bloch phases)."""
import os, sys, json
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np, exgc143 as P, exgc143_run as RUN
REC = Path(os.environ.get('GC143_REC', ROOT / 'results/EX-GC143/records'))
OUT = Path(os.environ.get('GC143_OUT', ROOT / 'results/EX-GC143'))


def main():
    out = {'max_rel_diff': 0.0, 'checked': 0}; pts = {p[0]: p for p in RUN.POINTS}; per = {}
    for f in sorted(REC.glob('*.json')):
        r = json.loads(f.read_text()); t = r['tag']
        if t == 'gate' or 'error' in r: continue
        _, sub, d, L, _, sb, plan = pts[t]
        vals = []
        for x in r['out']['rows']:
            vals.append(np.mean(x['r']) if abs(x['k'] - 0.1) < 1e-12 else None)
        per.setdefault(t, []).append(r)
        if r['s'] % 8 != 0 or t == 'B4L5': continue          # B4L5 penalty solves are too slow (fill); not rechecked
        b = P.build(sub, L, d, None if sb is None else sb + r['s'])
        for x in r['out']['rows']:
            if abs(x['k'] - 0.1) > 1e-12 or x['dir'] not in ('111', '1111'): continue
            lam, _ = P.lam_photon(b, x['k'] * RUN.unit(x['dir']))
            out['max_rel_diff'] = max(out['max_rel_diff'], float(np.max(abs(lam - np.array(x['lam']))) / x['k'] ** 2))
        out['checked'] += 1
    for t, recs in per.items():
        al, A = [], []
        for r in recs:
            m = {}
            for x in r['out']['rows']:
                if abs(x['k'] - 0.1) < 1e-12: m[x['dir']] = sum(x['lam']) / len(x['lam']) / 0.01 - 1
            ds = list(m); al.append(sum(m.values()) / len(m) / 0.01); A.append((m[ds[-1]] - m[ds[0]]) / 0.01)
        al, A = np.array(al), np.array(A)
        out[t] = dict(n=len(al), alpha=float(np.median(al)), alpha_mean=float(al.mean()), A=float(A.mean()),
                      A_boot_se=float(np.std([np.random.default_rng(i).choice(A, len(A)).mean() for i in range(2000)])) if len(A) > 1 else 0.0)
    (OUT / 'recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))


if __name__ == '__main__': main()
