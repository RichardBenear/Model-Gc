"""EX-GC150 scorer (frozen with spec/EX-GC150_plan.md before the run).  CVM, our construction."""
import json, glob
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC150'
C_EH = -7.9e-5                                                     # EH TT coefficient per unit volume per phase
dk2 = lambda L: (2 * np.pi * 2 / L) ** 2 - (2 * np.pi / L) ** 2   # k2^2 - k1^2
coef = lambda D, L: D / (2 * L ** 4 * dk2(L))                      # D = 2 V C (k2^2 - k1^2)


def load(pat): return [json.loads(Path(p).read_text())['out']['D'] for p in sorted(glob.glob(str(pat)))]


def ms(x): x = np.asarray(x, float); return float(x.mean()), float(x.std(ddof=1) / np.sqrt(len(x)))


def main():
    A = load(OUT / 'records/D_L12_H085_s*_p1.json'); B = load(OUT / 'records/D_L8_H090_s*_p1.json')
    H85 = load(ROOT / 'results/EX-GC149/records/D_L8_H085_s*_p1.json')
    mA, sA = ms(A); mB, sB = ms(B); m8, s8 = ms(H85)
    CA, sCA = coef(mA, 12), coef(sA, 12); C8, sC8 = coef(m8, 8), coef(s8, 8)
    res = dict(A=dict(n=len(A), D=A, mean=mA, se=sA, C=CA, C_se=sCA, ratio_EH=CA / C_EH, ratio_EH_se=sCA / abs(C_EH)),
               B=dict(n=len(B), D=B, mean=mB, se=sB, ratio_EH=coef(mB, 8) / C_EH),
               H085_box8=dict(n=len(H85), mean=m8, se=s8, C=C8, C_se=sC8, ratio_EH=C8 / C_EH),
               forecasts_box12=dict(k2_const=-0.70, EH_plus_k4=-1.81, pure_EH=-2.69))
    res['A1_sign_holds'] = 'PASS' if mA <= -3 * sA else 'FAIL'
    res['A2_grows_toward_EH'] = 'PASS' if CA - C8 <= -3 * np.hypot(sCA, sC8) else 'FAIL'
    res['B1_more_even_stronger'] = 'PASS' if mB - m8 <= -3 * np.hypot(sB, s8) else 'FAIL'
    res['decision'] = ('approaching EH at longer waves: propose box 16 at rmin 0.85' if res['A1_sign_holds'] == 'PASS' and res['A2_grows_toward_EH'] == 'PASS'
                       else 'stable EH-sign k^2 term; strength = ratio_EH of EH (G larger by 1/ratio)' if res['A1_sign_holds'] == 'PASS'
                       else 'sign does not hold at box 12: report')
    (OUT / 'scores.json').write_text(json.dumps(res, indent=1) + '\n'); print(json.dumps(res, indent=1))


if __name__ == '__main__': main()
