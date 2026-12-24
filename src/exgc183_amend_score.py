"""EX-GC183 Amendment 1 analysis (post hoc; frozen scores in EX-GC183_score.json kept). No-cutoff kernel parts:
stiffness B (Richardson, as the frozen scorer); entropy S/(pi R^2) at R 8, 10 compared with the 5-sigma kernel at the same
R and samples; eta from the 5-sigma kernel fit scaled by the no-cutoff/5-sigma S/A ratio at R 8, 10.
python src/exgc183_amend_score.py -> results/EX-GC183/EX-GC183_amend1_score.json"""
import json, importlib.util
from pathlib import Path
import numpy as np
sp = importlib.util.spec_from_file_location('s', 'src/exgc183_score.py'); src = Path('src/exgc183_score.py').read_text().split("P = {n: part(n)")[0]
ns = {}; exec(src, ns); part = ns['part']; out = {}
for m in ('0.5', '1.0'):
    a = part(f'kernel_nocut_m{m}'); b = json.loads(Path(f'results/EX-GC183/EX-GC183_kernel_m{m}.json').read_text())
    c = json.loads(Path(f'results/EX-GC183/EX-GC183_kernel_nocut_m{m}.json').read_text())
    ratio = {}
    for R in ('8', '10'):
        keys = [k for k, v in c['ent'].items() if str(v['R']) == R]
        s_nc = np.mean([np.mean(list(c['ent'][k]['S'].values())) for k in keys]); s_5 = np.mean([np.mean(list(b['ent'][k]['S'].values())) for k in keys])
        ratio[R] = float(s_nc / s_5)
    eta5 = part(f'kernel_m{m}')['eta']; eta = eta5 * np.mean(list(ratio.values()))
    out[f'm{m}'] = dict(B_cross=a['B_cross'], B_plus=a['B_plus'], B=a['B'], cross_over_plus_minus1=a['cross_over_plus_minus1'], uniform_per_V=a['uniform_per_V'],
                        entropy_ratio_nocut_over_5sigma=ratio, eta_5sigma_fit=eta5, eta=float(eta), inv4G=a['inv4G'], R=float(eta / a['inv4G']), cpu_core_h=a['cpu_core_h'])
out['R_ratio_m1_over_m05'] = out['m1.0']['R'] / out['m0.5']['R']
Path('results/EX-GC183/EX-GC183_amend1_score.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))
