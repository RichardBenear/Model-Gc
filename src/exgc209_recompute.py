"""EX-GC209 separate recomputation.  CVM, our construction.   python src/exgc209_recompute.py
Shares with src/exgc209.py only the quoted observational numbers.  Different routes:
 (a) D1 from the closed form 1/(16 pi G) = s^2 STr[m^2 ln m^2]/(24 pi^2) (exgc144_score), with the s^2 ln s^2 STr m^2
     piece evaluated explicitly (it vanishes because STr m^2 = 0), not the proper-time quadrature;
 (b) Hubble time from 977.79/H0 Gyr; e-folds from T in kelvin with g_s ratio applied to T^3 (entropy per comoving volume);
 (c) budgets as 2-sigma bounds on the drift rate divided by the expansion rate, written out separately."""
import sys, json, math
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
from exgc144_score import C, MS   # PV weights and mass ratios of GC144

out = {}
STr2 = float(C @ MS ** 2); STr2ln = float(C @ (MS ** 2 * np.log(MS ** 2)))
vals = {}
for s in (0.25, 0.5, 1, 2, 4):
    m = s * MS; strace = float(C @ (m ** 2 * np.log(m ** 2)))          # = s^2 STr2ln + s^2 ln s^2 STr2
    vals[s] = s * s / (2 * strace / (24 * np.pi ** 2))                    # 8 pi G s^2
out['D1'] = dict(STr_m2=STr2, values={str(k): v for k, v in vals.items()},
                 rel_spread=max(vals.values()) / min(vals.values()) - 1)
tH_yr = 977.792 / 67.4 * 1e9
kB_eV = 8.617333262e-5
T0_K = 2.7255
def efolds(T_MeV, gs):
    T_K = T_MeV * 1e6 / kB_eV
    return math.log(((gs / 3.909) * (T_K / T0_K) ** 3) ** (1 / 3))
n1 = efolds(1.0, 10.75); n2 = efolds(0.07, 3.909)
b = dict(Gm2_llr=22.3e-14 * tH_yr, Gm2_bbn=-math.log(0.94) / n1, mu_quasar=3.5612e-7 / math.log(1.89),
         mu_clock=80e-18 * tH_yr, alpha_clock=3.2e-18 * tH_yr)
out['D3'] = dict(hubble_time_yr=tH_yr, efolds_1MeV=n1, efolds_0p07MeV=n2, budgets=b)
bG = min(b['Gm2_llr'], b['Gm2_bbn']); bal = b['alpha_clock']; bmu = min(b['mu_quasar'], b['mu_clock'])
out['D4'] = dict(s_max_G=(bG / 2) ** 0.5, s_max_mu=(bmu / 2) ** 0.5, s_max_alpha=(bal / 2) ** 0.5)
out['D5'] = dict(log10_drop_1MeV=3 * n1 / math.log(10), log10_drop_0p07MeV=3 * n2 / math.log(10),
                 n_today_min_alpha=(1.5 / bal) ** 2)
Path(ROOT / 'results/EX-GC209/EX-GC209_recompute.json').write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1))
