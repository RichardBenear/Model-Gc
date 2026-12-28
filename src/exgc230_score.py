"""EX-GC230 scorer: EX-GC203 rules unchanged (exgc229_score.table) on the Lz 32 networks; frozen forecasts L1-L4 (explore/LOG.md row 2026-12-28)."""
import json, numpy as np
from exgc229_score import RES, load, table
from scipy.stats import t as tdist
r, inc = load('EX-GC230'); r9, _ = load('EX-GC229')
res = {k: table(r, k) for k in ('holonomy', 'metric', 'wilson', 'scalar')}; ref = table(r9, 'holonomy')
h = res['holonomy']; m = res['metric']; rel = (h['_sh'] @ [4 / 3, -1 / 3]) / (m['_sh'] @ [4 / 3, -1 / 3])
L2d = h['shear_n'][1][0] - ref['shear_n'][0][0]; L2s = np.hypot(h['shear_n'][1][1], ref['shear_n'][0][1])
pts = dict(k2=[(2 * np.pi / 32) ** 2, (2 * np.pi / 32 * 2) ** 2, (2 * np.pi / 16) ** 2, (2 * np.pi / 16 * 2) ** 2],
           holonomy=[h['shear_n'][0], h['shear_n'][1], ref['shear_n'][0], ref['shear_n'][1]])
fc = dict(L1=bool(.097 <= h['shear_n'][0][0] <= .112), L2=bool(abs(L2d) <= 3 * L2s), L2_diff=[float(L2d), float(L2s)], L3=bool(abs(h['shear'][0] / m['shear'][0] - 1) <= .05),
          L3_ratio=[float(h['shear'][0] / m['shear'][0]), float(np.std(rel, ddof=1) / np.sqrt(len(rel)))], L4=h['one_G'] != 'FAIL')
for d in list(res.values()) + [ref]: d.pop('_sh')
out = dict(networks=len(r), dropped=inc, cpu_core_h=sum(q['cpu_s'] for q in r) / 3600, results=res, holonomy_shear_vs_k2=pts, forecasts=fc)
if __name__ == '__main__':
    (RES / 'EX-GC230/EX-GC230_score.json').write_text(json.dumps(out, indent=1) + '\n'); f = lambda p: '%.5f(%.5f)' % tuple(p)
    print('networks', len(r), 'dropped', inc, 'core-h %.3f' % out['cpu_core_h'])
    for k, v in res.items(): print(k, v['n'], '\n  shear', *map(f, v['shear_n']), '->', f(v['shear']), '\n  size', *map(f, v['size_n']), '->', f(v['size']), '\n  ratio', f(v['ratio']), 'half %.3f' % v['half_width'], v['one_G'])
    print('holonomy shear vs k2', [(round(a, 4), f(b)) for a, b in zip(pts['k2'], pts['holonomy'])]); print(fc)
