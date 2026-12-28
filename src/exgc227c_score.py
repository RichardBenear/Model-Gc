"""EX-GC227 Stage C scorer (frozen LOG row 2026-12-28): kappa = (d2_cos + d2_sin - d2_uni)/(-k^2 V); networks s=0..11 (r=1), s=0..7 (r=0.5) scored, extras reported unscored."""
import json, numpy as np
from pathlib import Path
R = Path(__file__).resolve().parents[1] / 'results/EX-GC227'; NS = {'1.0': 12, '0.5': 8}


def kap(rec, key):
    d = rec['d2']; box = np.array(rec['box']); k2 = (2 * np.pi / box[2]) ** 2; V = box.prod()
    return (d['tt1_cos1'][key] + d['tt1_sin1'][key] - d['tt1_uni'][key]) / (-k2 * V)


def load(r):
    recs = sorted((json.loads(p.read_text()) for p in (R / f'stageC_r{r}' / 'records').glob('s*.json')), key=lambda x: x['s']); return recs


out = {}
for r, n in NS.items():
    recs = load(r); sc = [x for x in recs if x['s'] < n]; assert len(sc) == n, (r, len(sc))
    def ms(f, rs=sc): a = np.array([f(x) for x in rs]); return dict(mean=float(a.mean()), se=float(a.std(ddof=1) / np.sqrt(len(a))), min=float(a.min()), max=float(a.max()))
    o = dict(n_scored=n, n_extra=len(recs) - n, wilson=ms(lambda x: kap(x, 'wilson')), shift=ms(lambda x: kap(x, 'shift_local')), scalar=ms(lambda x: kap(x, 'scalar')),
             corrected=ms(lambda x: kap(x, 'wilson') + kap(x, 'shift_local')), corrected_all=ms(lambda x: kap(x, 'wilson') + kap(x, 'shift_local'), recs),
             ratio_corrected_to_scalar=ms(lambda x: (kap(x, 'wilson') + kap(x, 'shift_local')) / kap(x, 'scalar')),
             shift_mean_a_vs_local=ms(lambda x: kap(x, 'shift_mean_a') / kap(x, 'shift_local')),
             direct=[dict(s=x['s'], ch=c, rel=abs(x['d2'][c]['lich_direct'] - x['d2'][c]['wilson'] - x['d2'][c]['shift_local']) / abs(x['d2'][c]['shift_local'])) for x in sc for c in ('tt1_cos1', 'tt1_sin1') if 'lich_direct' in x['d2'][c]],
             cpu_core_h=sum(x['cpu_s'] for x in recs) / 3600, risky=sum(sum(sum(v) for v in x['risky'].values()) for x in recs))
    out[r] = o
s1, s5 = out['1.0'], out['0.5']; ratio = s5['shift']['mean'] / s1['shift']['mean']
out['forecasts'] = dict(C1=bool(s1['corrected']['min'] > 0), C2=bool(0.08 <= s1['shift']['mean'] <= 0.18), C3=bool(s5['corrected']['mean'] > 0 and 0.3 <= ratio <= 0.7), C3_ratio=ratio,
                        C4=bool(max(d['rel'] for d in s1['direct'] + s5['direct']) < 1e-3))
(R / 'stageC_score.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))
