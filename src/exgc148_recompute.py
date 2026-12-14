"""EX-GC148 recompute: D rebuilt from the per-flavour values in each record (PV weights applied here), then mean and
SE, compared with scores.json.  Separate analysis path from the scorer.  CVM, our construction."""
import json, glob, statistics
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC148'
C = (1.0, -2.0, 9 / 7, -2 / 7)
Ds = []
for p in sorted(glob.glob(str(OUT / 'records/D_L12_*_p1.json'))):
    ch = json.loads(Path(p).read_text())['out']['ch']; Pi = {c: sum(w * v for w, v in zip(C, ch[c]['flav'])) for c in ch}
    Ds.append(Pi['cos2'] + Pi['sin2'] - Pi['cos1'] - Pi['sin1'])
m = statistics.fmean(Ds); se = statistics.stdev(Ds) / len(Ds) ** 0.5; sc = json.loads((OUT / 'scores.json').read_text())
out = dict(n=len(Ds), D_mean=m, D_se=se, diff_mean=abs(m - sc['D_mean']), diff_se=abs(se - sc['D_se']))
(OUT / 'recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(out)
