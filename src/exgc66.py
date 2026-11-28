"""EX-GC66: lambda at linear order (P at kappa0/4; lambda = 4.5) and the two-site coincidence-rate weight W = N_x N_{x+a} on
the momentum source (PN2), per-local-tick contrast (PNm2) and reciprocal (RPN2), in the 55/64 pair (n = 49, T = 8).
Plan: spec/EX-GC66_plan.md. EXPLORATORY. Our construction; not LaViolette's Model G and not Chain Theory."""
import json, sys, time, platform
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc51 as G, exgc52 as S, exgc53 as T53, exgc54 as X54, exgc55 as X55, exgc64 as Q64

ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / "results" / "EX-GC66"; Nf = G.Nf; shp = G.shp
_c55 = Q64._c55


def Wl(N):
    return np.stack([N * shp(N, a, 1) for a in range(3)])


def coupling(psi, N, m, B, rule):
    if rule in ("PN2", "PNm2", "RPN2"):
        P = T53.link_P(psi); W = Wl(N)
        if rule == "PN2":
            return T53.Hb(psi, B), W * P, P
        if rule == "PNm2":
            return T53.Hb(psi, B), np.where(W > 0, P / np.where(W > 0, W, 1), 0.0), P
        return T53.Hb(psi, W * B), W * P, W * P
    return Q64.coupling(psi, N, m, B, rule)


X55.coupling = coupling


def strength(rule, kscale, n=49):
    p1, p2, kap, m, c = Q64.setup(0.2, kscale, None, n); ps = [p1, p2]; f, g, info = S.initial_field(ps, [m, m], 0.0, kap, n, c, 0.2); N = Nf(f)
    P = sum(T53.link_P(p) for p in ps)[0].sum(); z = np.zeros((3, n, n, n))
    src = sum(coupling(p, N, m, z, rule)[1] for p in ps)[0].sum(); cpl = sum(coupling(p, N, m, z, rule)[2] for p in ps)[0].sum()
    s = 4 * src / P; return dict(s=float(s), coupling_ratio=float(cpl / P), lam_eff=float(s * cpl / P))


def run_pair(V, rule, kscale, lam=4.0, n=49, T=8.0, dt=0.1):
    p1, p2, kap, m, c = Q64.setup(V, kscale, None, n); out = dict(V=V, rule=rule, kscale=kscale, lam=lam, n=n, T=T, dt=dt, kappa=kap, runs={})
    for lab, ps in (("pair", [p1, p2]), ("one", [p1])):
        t0 = time.time(); f, g, info = S.initial_field(ps, [m] * len(ps), 0.0, kap, n, c, V); N = Nf(f); z = np.zeros((3, n, n, n))
        if rule == "P":
            j0 = X54.source(ps, N, [m] * len(ps), "P"); B, gB = X54.initial_shift(j0, kap, lam, n, V)
            _, hist = X54.evolve(ps, [m] * len(ps), f, g, B, gB, kap, lam, T, dt, "P")
        else:
            j0 = sum(coupling(p, N, m, z, rule)[1] for p in ps); B, gB = X54.initial_shift(j0, kap, lam, n, V)
            _, h = X55.evolve(ps, [m] * len(ps), f, g, B, gB, kap, lam, T, dt, rule); hist = [(x["t"], x["Py"]) for x in h]
        out["runs"][lab] = dict(t=[x[0] for x in hist], Py=[x[1] for x in hist], wall=time.time() - t0, j0_tot=j0.sum(axis=(1, 2, 3)).tolist())
        print("66 %s V %.2f k %.2f lam %.2f %s %.0fs" % (rule, V, kscale, lam, lab, time.time() - t0), flush=True)
    t = np.array(out["runs"]["pair"]["t"]); P1 = np.array([p[0] for p in out["runs"]["pair"]["Py"]]) - np.array([p[0] for p in out["runs"]["one"]["Py"]])
    out["F1"] = float(np.polyfit(t, P1, 2)[1]); return out


def part_checks():
    res = {}; rng = np.random.default_rng(66); n = 13; m = 0.6; one = np.ones((n,) * 3); B = 1e-3 * rng.standard_normal((3, n, n, n))
    ps = rng.standard_normal((n, n, n, 4)) + 1j * rng.standard_normal((n, n, n, 4)); ph = rng.standard_normal((n, n, n, 4)) + 1j * rng.standard_normal((n, n, n, 4))
    base = coupling(ps, one, m, B, "P")
    res["C2"] = max(float(np.abs(coupling(ps, one, m, B, r)[i] - base[i]).max()) for r in ("PN2", "PNm2", "RPN2") for i in (0,) ) 
    res["C2_src"] = max(float(np.abs((coupling(ps, one, m, B, r)[1] - base[1])[:, :-1, :-1, :-1]).max()) for r in ("PN2", "PNm2", "RPN2"))
    N = 1 + 0.02 * rng.standard_normal((n, n, n)); Hps, s, jc = coupling(ps, N, m, B, "RPN2"); Hph = coupling(ph, N, m, B, "RPN2")[0]
    res["C3_herm"] = float(abs(np.vdot(ph, Hps) - np.vdot(Hph, ps)) / abs(np.vdot(ph, Hps)))
    res["C3_expect"] = float(abs(np.real(np.vdot(ps, Hps)) + np.sum(B * jc)) / abs(np.sum(B * jc)))
    res["strength"] = {f"{r}_{k}": strength(r, k) for r in ("P", "PN2", "PNm2", "RPN2") for k in (0.25, 0.5, 1.0, 2.0)}
    print(json.dumps(res, indent=1), flush=True); return res


def save(name, res, t0):
    res["_meta"] = dict(wall_s=time.time() - t0, platform=platform.platform(), python=platform.python_version(), numpy=np.__version__)
    (OUT / f"EX-GC66_{name}.json").write_text(json.dumps(res, indent=1, default=float))


JOBS = {"P_q_0": (0.0, "P", 0.25, 4.0), "P_q_2": (0.2, "P", 0.25, 4.0), "L45_shal_2": (0.2, "P", 0.5, 4.5), "L45_deep_2": (0.2, "P", 2.0, 4.5),
        "PN2_shal_2": (0.2, "PN2", 0.5, 4.0), "PN2_base_2": (0.2, "PN2", 1.0, 4.0), "PN2_deep_2": (0.2, "PN2", 2.0, 4.0),
        "PNm2_shal_2": (0.2, "PNm2", 0.5, 4.0), "PNm2_deep_2": (0.2, "PNm2", 2.0, 4.0), "RPN2_shal_2": (0.2, "RPN2", 0.5, 4.0), "RPN2_deep_2": (0.2, "RPN2", 2.0, 4.0),
        "PN2_base_0": (0.0, "PN2", 1.0, 4.0)}

if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True); job = sys.argv[1]; t0 = time.time()
    if job == "checks":
        save(job, part_checks(), t0)
    else:
        V, rule, k, lam = JOBS[job]; save(job, run_pair(V, rule, k, lam), t0)
