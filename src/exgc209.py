"""EX-GC209 desk: drift budget for Newton's constant and particle masses if the vacuum's population is fixed.
CVM, our construction.   python src/exgc209.py  ->  results/EX-GC209/EX-GC209_results.json
Forecasts D1-D6 are in explore/LOG.md (2026-12-27).  Observational inputs (2 sigma = |central| + 2 x sigma):
  lunar laser ranging  dG/dt/G = (7.1 +- 7.6)e-14 /yr          Hofmann & Mueller 2018 (CQG 35, 035015)
  BBN                  G_BBN/G0 = 0.99 +0.06 -0.05 (95.4%)     Alvey et al. 2020, arXiv 1910.10730
  methanol, z = 0.89   dmu/mu = (-1.0 +- 0.8 stat +- 1.0 sys)e-7  Bagdonaite et al., arXiv 1311.3438
  optical clocks       dalpha/dt/alpha = 1.0(1.1)e-18 /yr, dmu/dt/mu = -8(36)e-18 /yr   Lange et al., arXiv 2010.06620
"""
import sys, json, math
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
from exgc144_recompute import eight_pi_G   # numerical proper-time integral with the GC144 PV masses

KM_PER_MPC = 3.0856775814913673e19; S_PER_YR = 365.25 * 86400
H0 = 67.4 / KM_PER_MPC * S_PER_YR                     # 1/yr
T0_MEV = 2.7255 * 8.617333262e-11                     # CMB temperature today, MeV


def efolds(T_mev, gs=3.909):
    """ln(R0/R) at photon temperature T, entropy conservation (g_s today 3.909)."""
    return math.log(T_mev / T0_MEV * (gs / 3.909) ** (1 / 3))


def main(out=ROOT / 'results/EX-GC209/EX-GC209_results.json'):
    R = {}
    # D1: 8 pi G in cell units times s^2 at several mass scales s (all masses scaled together)
    ss = [0.25, 0.5, 1.0, 2.0, 4.0]; g = {s: eight_pi_G(s) * s * s for s in ss}
    spread = max(g.values()) / min(g.values()) - 1
    R['D1'] = dict(eight_pi_G_times_s2={str(s): g[s] for s in ss}, rel_spread=spread, pass_=spread < 1e-9)
    # D3: budgets per e-fold of the scale factor
    llr = (abs(7.1) + 2 * 7.6) * 1e-14 / H0
    N_bbn_1MeV = efolds(1.0, gs=10.75); N_bbn_D = efolds(0.07)
    bbn = max(abs(math.log(0.99 + 0.06)), abs(math.log(0.99 - 0.05))) / N_bbn_1MeV
    mu_q = (1.0 + 2 * math.hypot(0.8, 1.0)) * 1e-7 / math.log(1.89)
    mu_c = (8 + 2 * 36) * 1e-18 / H0
    al_c = (1.0 + 2 * 1.1) * 1e-18 / H0
    bG, bmu, bal = min(llr, bbn), min(mu_q, mu_c), al_c
    R['D3'] = dict(H0_per_yr=H0, efolds_since_1MeV=N_bbn_1MeV, efolds_since_0p07MeV=N_bbn_D,
                   G_llr=llr, G_bbn=bbn, llr_over_bbn=llr / bbn, mu_quasar=mu_q, mu_clock=mu_c, alpha_clock=al_c,
                   budget=dict(Gm2=bG, mu=bmu, alpha=bal),
                   pass_=(1e-3 <= bG <= 1e-2) and (1 / 3 <= llr / bbn <= 3) and (1e-7 <= bmu <= 3e-6)
                   and (1e-8 <= bal <= 1e-7))
    # D4: route (I), s grows like R; corrections X = X0 (1 + c s^2), c = 1 -> d lnX / d ln R = 2 c s^2
    s_G = math.sqrt(bG / 2); s_mu = math.sqrt(bmu / 2); s_al = math.sqrt(bal / 2)
    R['D4'] = dict(s_max_G=s_G, s_max_mu=s_mu, s_max_alpha=s_al, pass_=0.02 <= s_G <= 0.06)
    # D5: route (II), constituents per effective cell n ~ R^-3; corrections c n^(-1/2), c = 1
    drop_1MeV = math.exp(3 * N_bbn_1MeV); drop_D = math.exp(3 * N_bbn_D)
    n_min = (0.5 / (bal / 3)) ** 2
    R['D5'] = dict(n_drop_since_1MeV=drop_1MeV, n_drop_since_0p07MeV=drop_D, n_today_min_alpha=n_min,
                   n_today_min_mu=(0.5 / (bmu / 3)) ** 2, n_today_min_G=(0.5 / (bG / 3)) ** 2,
                   pass_drop_1MeV=1e25 <= drop_1MeV <= 1e26, pass_drop_0p07MeV=1e25 <= drop_D <= 1e26,
                   pass_n=1e14 <= n_min <= 1e16)
    Path(out).write_text(json.dumps(R, indent=1)); print(json.dumps(R, indent=1))


if __name__ == '__main__':
    main(*sys.argv[1:])
