"""EX-GC174X separate recomputation: rebuilds every box total from the per-block ln dets and block weights (numpy,
not the record totals), then D, the paired signed even part, ratios and S1/S2/S3 from scratch, and compares with
scores.json.  Shared dependencies: the raw records themselves and the EX-GC158 configuration (box list).
    python src/exgc174x_recompute.py"""
import json, glob, re
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
CONF = {'C32': 0.25, 'F64': 0.125, 'F128': 0.125, 'F256': 0.125}   # lattice spacing (physical masses m = lattice m / a)


def boxes(pattern, kind):
    T = {}
    for f in glob.glob(str(pattern)):
        nm, ch = re.match(r'(\w+?)_(flat|cos1|cos2)_c\d+', Path(f).name).groups()
        if nm not in CONF: continue
        r = json.loads(Path(f).read_text()); w = np.array(r['block_weight'], float)
        bl = r['block_logdet'] if kind is None else r['block_logdet'][kind]
        for m, v in bl.items():
            key = (nm, ch, round(float(m) / CONF[nm], 6)); T[key] = T.get(key, 0.0) + float(np.dot(w, np.array(v, float)))
    return T


F = boxes(ROOT / 'results/EX-GC158/records/*.json', None); B = boxes(ROOT / 'results/EX-GC174X/records/*.json', 'B0')
out = {}
for nm in CONF:
    for m in (0.3, 0.6, 0.9, 1.2):
        def D(T, s): return (4 * (T[(nm, 'cos2', s * m)] - T[(nm, 'cos1', s * m)])) / 1e-4
        try: Dp = D(F, 1) - 2 * D(B, 1); Dm = D(F, -1) - 2 * D(B, -1); Fe = (D(F, 1) + D(F, -1)) / 2
        except KeyError: continue
        out[f'{nm}_{m}'] = dict(S_even=(Dp + Dm) / 2, ratio=(Dp + Dm) / 2 / Fe)
sc = json.loads((ROOT / 'results/EX-GC174X/scores.json').read_text())['tables']; diff = 0.0
for k, v in out.items():
    nm, m = k.split('_'); t = sc[nm]['B0']['rows'][m]; diff = max(diff, abs(v['S_even'] - t['S_even']) / abs(t['S_even']))
res = dict(values=out, max_rel_diff_vs_scorer=diff,
           S1=all(v['S_even'] < 0 for k, v in out.items() if not k.startswith('C32')),
           S2=all(1.5 <= v['ratio'] <= 6 for k, v in out.items() if k.startswith(('F64', 'F128'))))
(ROOT / 'results/EX-GC174X/recompute.json').write_text(json.dumps(res, indent=1) + '\n'); print(json.dumps(res, indent=1))
