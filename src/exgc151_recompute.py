"""EX-GC151 recompute: Pi per channel from per-flavour values (PV weights here); uni means per point type and D for R."""
import json, glob, statistics
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC151'; C = (1.0, -2.0, 9 / 7, -2 / 7)
sc = json.loads((OUT / 'scores.json').read_text()); out = {}
pi = lambda o, c: sum(w * v for w, v in zip(C, o['ch'][c]['flav']))
for tag in ('P', 'H085', 'R'):
    O = [json.loads(Path(p).read_text())['out'] for p in sorted(glob.glob(str(OUT / f'records/L8_{tag}_s*.json')))]
    u = [pi(o, 'uni') for o in O]; out[tag] = dict(uni=statistics.fmean(u), diff=abs(statistics.fmean(u) - sc['uni'][tag][0]))
    if tag == 'R':
        D = [pi(o, 'cos2') + pi(o, 'sin2') - pi(o, 'cos1') - pi(o, 'sin1') for o in O]; out['D_R'] = statistics.fmean(D); out['D_R_diff'] = abs(out['D_R'] - sc['D_R'][0])
(OUT / 'recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(out)
