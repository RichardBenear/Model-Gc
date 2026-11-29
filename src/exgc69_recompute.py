"""EX-GC69 recomputation -> results/EX-GC69/recompute.json. (1) F1 by an explicit lstsq design matrix [1, t, t^2], full window
and t >= 2, for every R, slope and lambda*. (2) Flat-N charges by a second path: spectral sums over the packet's k-weights,
q/E = sum w (m^2 + 2 sin^2 k)/E / sum w E and P/(E v) = sum w sin k_x / (sum w E * <v_g>) (positive band, naive r = 0).
(3) POST HOC (not registered): the eta_q field-generation predictor for the width scan (sigma = 4, 6.5).
Shared: records, builders, evolve. EXPLORATORY. Our construction; not LaViolette's Model G and not Chain Theory."""
import json, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / "src"))
L = lambda d, k: json.loads((ROOT / "results" / d / f"{d}_{k}.json").read_text()); G = "EX-GC69"
def F1(d, k, tmin):
    r = L(d, k)["runs"]; t = np.array(r["pair"]["t"]); y = np.array([a[0] - b[0] for a, b in zip(r["pair"]["Py"], r["one"]["Py"])]); m = t >= tmin - 1e-9
    return float(np.linalg.lstsq(np.stack([np.ones(m.sum()), t[m], t[m] ** 2], 1), y[m], rcond=None)[0][1])
g = lambda V: 1 / np.sqrt(1 - V * V); out = {}
for tmin in (0.0, 2.0):
    rest = F1("EX-GC67", "PN2_L426_shal_0", tmin); RB = lambda k, V: F1(G, k, tmin) / rest * g(V)
    b4, b426, b0, b03, b43 = RB("B_L4_2", .2), RB("B_L426_2", .2), RB("B_L0_2", .2), RB("B_L0_3", .3), RB("B_L4_3", .3); s = (b426 - b4) / 0.26
    w = {sg: F1(G, f"{k}_L4_2", tmin) / F1(G, f"{k}_L4_0", tmin) * g(.2) for sg, k in ((4.0, "S4"), (6.5, "S65"))}
    w[5.0] = F1("EX-GC68", "PN2_L4_2", tmin) / rest * g(.2)
    out[f"tmin_{tmin}"] = dict(boost_R4=b4, boost_slope=s, boost_lamstar=4 + (b4 - 1) / abs(s), boost_L0_ratio=(b03 - 1) / (b0 - 1),
                               boost_D3_4=b43 - (1 + 2.25 * (b4 - 1)), width_R=w)
import exgc51 as Gm, exgc52 as S, exgc69 as X, exgc66 as Q66
spec = {}
for V in (0.1, 0.2, 0.3):
    for prep in ("nom", "boost"):
        m, n, sig = 0.6, 49, 5.0
        if prep == "nom":
            _, K, w = S.packet_k(n, m, 0.0, (24, 17, 24), sig, (S.k_for_v(V, m, 0.0), 0, 0))
        else:
            _, K, w = X.packet_boost(n, m, (24, 17, 24), sig, V)
        E = Gm.disp(K, 1, m, 0); sk = np.sin(K); h = 1e-6; e = np.zeros(3); e[0] = h
        vg = (Gm.disp(K + e, 1, m, 0) - Gm.disp(K - e, 1, m, 0)) / (2 * h); Em = np.sum(w * E)
        spec[f"{prep}_{V}"] = dict(q_over_E=float(np.sum(w * (m ** 2 + 2 * np.sum(sk ** 2, -1)) / E) / Em), P_over_Ev=float(np.sum(w * sk[..., 0]) / (Em * np.sum(w * E * vg) / Em)))
out["spectral_flat"] = spec
# post hoc: eta_q for the width scan (well, base, nominal, V = 0.2)
ph = {}
for sig in (4.0, 6.5):
    gr = X.E67.GRID["base"]; p1, p2, c = X.make(0.2, gr, "nom", sig); _, _, kap, _, _ = X.setup_factory("nom", sig)(0.2, 0.5, gr)
    f, gg, info = S.initial_field([p1, p2], [0.6, 0.6], 0.0, kap, 49, c, 0.2); N = Gm.Nf(f); z = np.zeros((3, 49, 49, 49))
    H = Gm.Hm(p1, N, 0.6, 0.0); E = float(np.real(np.vdot(p1, H)))
    xe = lambda p: float(np.sum(np.arange(49)[:, None, None] * np.real(np.sum(p.conj() * Gm.Hm(p, N, 0.6, 0.0), -1))))
    def rk(p, dt):
        k1 = -1j * Gm.Hm(p, N, 0.6, 0.0); k2 = -1j * Gm.Hm(p + dt / 2 * k1, N, 0.6, 0.0); k3 = -1j * Gm.Hm(p + dt / 2 * k2, N, 0.6, 0.0); k4 = -1j * Gm.Hm(p + dt * k3, N, 0.6, 0.0)
        return p + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    vE = (xe(rk(p1, 1e-3)) - xe(rk(p1, -1e-3))) / 2e-3 / E; q = float(Gm.charge(p1, N, 0.6, 0.0).sum()); jW = float(Q66.coupling(p1, N, 0.6, z, "PN2")[1][0].sum())
    eq = jW * (1 + vE ** 2) / (q * vE); ph[str(sig)] = dict(etaq_PN2=eq, lam_pred=4 / eq)
out["posthoc_width_eta"] = ph
(ROOT / "results/EX-GC69/recompute.json").write_text(json.dumps(out, indent=1, default=float)); print(json.dumps(out, indent=1, default=float))
