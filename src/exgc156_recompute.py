"""EX-GC156 recompute: a = 1/8 even part straight from the chunk records (own loops), compared with scores.json.
CVM, our construction."""
import json, glob, os
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; OUT = Path(os.environ.get('GC156_OUT', ROOT / 'results/EX-GC156'))
W = {0.3: 1.0, 0.6: -2.0, 0.9: 9 / 7, 1.2: -2 / 7}


def main():
    S = json.loads((OUT / 'scores.json').read_text()); ld = {}
    for f in sorted(glob.glob(str(OUT / 'records/S8_*.json'))):
        r = json.loads(Path(f).read_text()); k = (r['task'][0], r['task'][1])
        for m, v in r['logdet'].items(): ld[(k, m)] = ld.get((k, m), 0.0) + v
    tot = 0.0
    for m, w in W.items():
        for sg in (1, -1):
            mm = str(round(sg * m / 8, 6))
            for ch, c in (('cos2', 1), ('sin2', 1), ('cos1', -1), ('sin1', -1)):
                tot += 0.5 * w * c * (ld[((ch, 0.01), mm)] + ld[((ch, -0.01), mm)] - 2 * ld[(('flat', 0.0), mm)]) / 1e-4
    out = dict(even=tot, diff=tot - S['S8']['even']); (OUT / 'recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(out)


if __name__ == '__main__': main()
