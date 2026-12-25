"""EX-GC186 (desk): does fixing the volume by counting (number = volume, unimodular) remove the wrong-sign scalar found
in EX-GC185? Same conventions as src/exgc185_helicity.py (3D static, Fierz-Pauli EH normalised to k^2 |h|^2 on TT).
With det g fixed, the transverse-trace scalar s P (trace 2s) is not allowed; its volume-preserving partner is
s (P - 2 k^ k^) (trace 0). The k^ k^ part is a longitudinal diffeomorphism, but one that changes the volume, so in a
counting (unimodular) theory it is NOT a gauge direction: the traceless mode is physical. CVM project, our construction.
python src/exgc186_unimodular.py -> results/EX-GC186/EX-GC186_unimodular.json"""
import json, importlib.util
import numpy as np
src = open('src/exgc185_helicity.py').read().split("out = {}")[0]          # reuse definitions only (no file writes)
ns = {}; exec(src, ns)
G, EH, P, kh, k2 = ns['G'], ns['EH'], ns['P'], ns['kh'], ns['k2']
modes = {'TT_cross': ns['modes']['TT_cross'], 'scalar_sP (volume-changing)': P.copy(),
         'scalar_unimodular s(P-2kk)': P - 2 * np.outer(kh, kh), 'longitudinal_kk (volume-changing gauge)': np.outer(kh, kh)}
out = {}
for n, h in modes.items():
    g = G(h); nrm = k2 * np.sum(h * h)
    out[n] = dict(trace=float(np.trace(h)), EH_per_k2h2=EH(h) / nrm, EH_raw_over_k2=EH(h) / k2, KZ_GG_over_k2=float(np.sum(g * g)) / k2 / k2,
                  curvature_same_as_sP=bool(np.allclose(g, G(P))) if 'scalar' in n else None)
json.dump(out, open('results/EX-GC186/EX-GC186_unimodular.json', 'w'), indent=1); print(json.dumps(out, indent=1))
