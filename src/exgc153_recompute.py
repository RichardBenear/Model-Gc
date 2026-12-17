"""EX-GC153 recompute: even part at s = 1 from an explicit index table (no exgc153_run helpers).  CVM, our construction."""
import json, glob
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC153'; O152 = ROOT / 'results/EX-GC152'
W = [1, -2, 9 / 7, -2 / 7]; IP = [3, 5, 6, 7]          # +0.3, +0.6, +0.9, +1.2 in the EX-GC152 list
IN = [4, 6, 7, 8]                                     # -0.3, -0.6, -0.9, -1.2 in the EX-GC153 list [0.3, -0.075, ...]


def main():
    S = json.loads((OUT / 'scores.json').read_text()); out = {}
    for t in ('P', 'H085'):
        v = []
        for f in sorted(glob.glob(str(OUT / f'records/D_L8_{t}_s*_p1.json'))):
            n = json.loads(Path(f).read_text())['out']['ch']; p = json.loads((O152 / 'records' / Path(f).name).read_text())['out']['ch']
            tot = 0.0
            for c, sg in (('cos2', 1), ('sin2', 1), ('cos1', -1), ('sin1', -1)):
                tot += sg * 0.5 * (sum(w * p[c]['flav'][i] for w, i in zip(W, IP)) + sum(w * n[c]['flav'][i] for w, i in zip(W, IN)))
            v.append(tot)
        out[t] = dict(even_s1=float(np.mean(v)), diff=float(np.mean(v) - S[t]['1.0']['even'][0]))
    (OUT / 'recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))


if __name__ == '__main__': main()
