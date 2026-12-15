"""EX-GC150 recompute: D per record from per-flavour values (PV weights here), mean/SE per part vs scores.json."""
import json, glob, statistics
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC150'; C = (1.0, -2.0, 9 / 7, -2 / 7)
sc = json.loads((OUT / 'scores.json').read_text()); out = {}
for part, pat in (('A', 'D_L12_H085_s*_p1.json'), ('B', 'D_L8_H090_s*_p1.json')):
    Ds = []
    for p in sorted(glob.glob(str(OUT / 'records' / pat))):
        ch = json.loads(Path(p).read_text())['out']['ch']; Pi = {c: sum(w * v for w, v in zip(C, ch[c]['flav'])) for c in ch}
        Ds.append(Pi['cos2'] + Pi['sin2'] - Pi['cos1'] - Pi['sin1'])
    m = statistics.fmean(Ds); se = statistics.stdev(Ds) / len(Ds) ** 0.5
    out[part] = dict(n=len(Ds), mean=m, se=se, diff_mean=abs(m - sc[part]['mean']), diff_se=abs(se - sc[part]['se']))
(OUT / 'recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(out)
