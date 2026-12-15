"""EX-GC149 recompute: D per record from the per-flavour values (PV weights applied here); mean and SE per point
type against scores.json.  Separate analysis path.  CVM, our construction."""
import json, glob, statistics
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC149'; C = (1.0, -2.0, 9 / 7, -2 / 7)
sc = json.loads((OUT / 'scores.json').read_text()); out = {}
for t in ('P', 'H060', 'H085'):
    Ds = []
    for p in sorted(glob.glob(str(OUT / f'records/D_L8_{t}_s*_p1.json'))):
        ch = json.loads(Path(p).read_text())['out']['ch']; Pi = {c: sum(w * v for w, v in zip(C, ch[c]['flav'])) for c in ch}
        Ds.append(Pi['cos2'] + Pi['sin2'] - Pi['cos1'] - Pi['sin1'])
    if len(Ds) > 1:
        m = statistics.fmean(Ds); se = statistics.stdev(Ds) / len(Ds) ** 0.5
        out[t] = dict(n=len(Ds), mean=m, se=se, diff_mean=abs(m - sc[t]['mean']), diff_se=abs(se - sc[t]['se']))
(OUT / 'recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(out)
