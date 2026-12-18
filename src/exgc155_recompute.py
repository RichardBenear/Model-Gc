"""EX-GC155 recompute: even parts at s = 1 for every config straight from the records (own loops, no scorer code),
compared with scores.json.  CVM, our construction."""
import json, glob, os
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; OUT = Path(os.environ.get('GC155_OUT', ROOT / 'results/EX-GC155'))
W = {0.3: 1.0, 0.6: -2.0, 0.9: 9 / 7, 1.2: -2 / 7}


def main():
    S = json.loads((OUT / 'scores.json').read_text()); out = {}
    for name, scale, key in [('A8', 1, ('A8', '1.0'))] + [(f'S{a}', a, ('S', str(a))) for a in (1, 2, 4)] + [(f'W{L}', 1, ('W', str(L))) for L in (16, 32, 64)]:
        ld = {}
        for f in glob.glob(str(OUT / f'records/{name}_*.json')):
            r = json.loads(Path(f).read_text()); ld[(r['task'][1], r['task'][2])] = r['logdet']
        if not ld: out[name] = 'missing'; continue
        tot = 0.0
        for m, w in W.items():
            for sg in (1, -1):
                mm = str(sg * round(m / scale, 6))
                for ch, c in (('cos2', 1), ('sin2', 1), ('cos1', -1), ('sin1', -1)):
                    tot += 0.5 * w * c * (ld[(ch, 0.01)][mm] + ld[(ch, -0.01)][mm] - 2 * ld[('flat', 0.0)][mm]) / 1e-4
        out[name] = dict(even=tot, diff=tot - S[key[0]][key[1]]['even'])
    (OUT / 'recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))


if __name__ == '__main__': main()
