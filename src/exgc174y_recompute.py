"""EX-GC174Y separate recomputation: box totals rebuilt from per-block values x block weights (numpy) for the
EX-GC174Y, EX-GC174X and EX-GC158 records; R1, N1, W1 re-derived and compared with scores.json.
Shared dependencies: the raw records.     python src/exgc174y_recompute.py"""
import json, glob, re
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; A = {'C32': 0.25, 'F64': 0.125}; E2 = 1e-4
KF = {'F0.7854': 2.0, 'F2.3562': 2.0}; KB = {'B1.5708': 2.0, 'B3.1416': 1.0}


def blocks_sum(files, kind=None, phys=True):
    T = {}
    for f in files:
        r = json.loads(Path(f).read_text()); w = np.array(r['block_weight'])
        for m, d in r['block_logdet'].items():
            if kind is not None: d = {kind: d} if not isinstance(d, dict) else d
            items = d.items() if isinstance(d, dict) else []
            for q, v in items: T[(m, q)] = T.get((m, q), 0.0) + float(w @ np.array(v))
    return T


out = {}
for box, a in A.items():
    def legacy(ch, kind):
        fs = glob.glob(str(ROOT / f"results/{'EX-GC158' if kind == 'F' else 'EX-GC174X'}/records/{box}_{ch}_c*.json")); T = {}
        for f in fs:
            r = json.loads(Path(f).read_text()); w = np.array(r['block_weight']); bl = r['block_logdet'] if kind == 'F' else r['block_logdet']['B0']
            for m, v in bl.items(): T[str(round(float(m) / a, 6))] = T.get(str(round(float(m) / a, 6)), 0.0) + float(w @ np.array(v))
        return T
    def ytot(part, ch):
        fs = glob.glob(str(ROOT / f'results/EX-GC174Y/records/{box}_{part}_{ch}_c*.json'))
        return blocks_sum(fs) if len(fs) == {'C32': 1, 'F64': 4}[box] else {}   # incomplete sets are not scored
    LF = {c: legacy(c, 'F') for c in ('cos1', 'cos2')}; LB = {c: legacy(c, 'B') for c in ('cos1', 'cos2')}
    for mp in ('0.3', '1.2'):
        ms = (mp, '-' + mp); o = {}
        tens = np.mean([4 * ((LF['cos2'][m] - LF['cos1'][m]) - 2 * (LB['cos2'][m] - LB['cos1'][m])) / E2 for m in ms]); o['tensor'] = tens
        R2 = {c: ytot('ring', c) for c in ('cos1', 'cos2')}
        if R2['cos1'] and R2['cos2']:
            def S(c, m): return sum(w * R2[c][(m, q)] for q, w in KF.items()) - 2 * (LB[c][m] + sum(w * R2[c][(m, q)] for q, w in KB.items()))
            o['ring'] = np.mean([4 * (S('cos2', m) - S('cos1', m)) / E2 for m in ms])
        C2 = {c: ytot('conf', c) for c in ('conf1_1', 'conf1_2')}
        if C2['conf1_1'] and C2['conf1_2']:
            cs = np.mean([4 * ((C2['conf1_2'][(m, 'F')] - C2['conf1_1'][(m, 'F')]) - 2 * (C2['conf1_2'][(m, 'B0')] - C2['conf1_1'][(m, 'B0')])) / E2 for m in ms])
            o['conf'] = cs; o['ratio'] = cs / tens
        for p in ('wils05', 'wils15'):
            W2 = {c: ytot(p, c) for c in ('cos1', 'cos2')}
            if W2['cos1'] and W2['cos2']:
                o[p] = np.mean([4 * ((W2['cos2'][(m, 'F')] - W2['cos1'][(m, 'F')]) - 2 * (W2['cos2'][(m, 'B0')] - W2['cos1'][(m, 'B0')])) / E2 for m in ms])
        out[f'{box}_{mp}'] = {k: float(v) for k, v in o.items()}
sc = json.loads((ROOT / 'results/EX-GC174Y/scores.json').read_text())['tables']; diff = 0.0
for k, v in out.items():
    box, mp = k.split('_'); t = sc[box]
    pairs = [(v['tensor'], t['tensor_noring'][mp]['S'])] + [(v[p], t[p][mp]['S']) for p in ('ring', 'conf', 'wils05', 'wils15') if p in v and p in t]
    for x, y in pairs: diff = max(diff, abs(x - y) / abs(y))
res = dict(values=out, max_rel_diff_vs_scorer=diff,
           R1=all(v.get('ring', 0) < 0 for v in out.values()), N1=[v.get('ratio') for k, v in out.items() if k.startswith('F64')],
           W1_complete_parts=all(v[p] < 0 for v in out.values() for p in ('wils05', 'wils15') if p in v))
(ROOT / 'results/EX-GC174Y/recompute.json').write_text(json.dumps(res, indent=1) + '\n'); print(json.dumps(res, indent=1))
