"""EX-GC202 amendment 1 scorer: 2+1 split of ln det K into field and cell volumes.  Einstein values per volume: shear -k^2/2, size +2 k^2.  python src/exgc202_2p1_score.py"""
import json
import numpy as np
from pathlib import Path
R = Path(__file__).resolve().parents[1] / 'results/EX-GC202'; r = [json.loads(p.read_text()) for p in sorted((R / 'records_2p1').glob('*.json'))]; k2 = (2 * np.pi / 8) ** 2; V = 512; out = dict(networks=len(r), cpu_core_h=sum(q['cpu_s'] for q in r) / 3600)
g = lambda q, c: np.array(q['d2'][c]); add = lambda a: np.append(a, [a[0] - a[2], a[1] - a[2]]); lab = ['det K r=1', 'det K r=0.5', 'cells', 'D+m r=1', 'D+m r=0.5']
S = np.array([add(g(q, 'tt1_cos') + g(q, 'tt1_sin') - g(q, 'uni')) / (-k2 * V) for q in r]); C = np.array([add(g(q, 'conf1_cos') + g(q, 'conf1_sin')) / (4 * k2 * V) for q in r])
for i, l in enumerate(lab): out[l] = dict(shear=[S[:, i].mean(), S[:, i].std(ddof=1) / len(r) ** .5], size=[C[:, i].mean(), C[:, i].std(ddof=1) / len(r) ** .5]); print(l, {k: np.round(v, 4).tolist() for k, v in out[l].items()})
(R / 'EX-GC202_2p1_score.json').write_text(json.dumps(out, indent=1)); print(out['cpu_core_h'])
