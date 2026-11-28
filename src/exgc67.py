"""EX-GC67: held-out test of lambda* = 4.26 (PN2 and P at a new depth kappa0/3, V = 0.3) and a refined lattice (spacing x2/3,
physical setup fixed) with a scalar-only (lambda = 0) control. Plan: spec/EX-GC67_plan.md. EXPLORATORY. Our construction; not
LaViolette's Model G and not Chain Theory."""
import json, sys, time, platform
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc51 as G, exgc52 as S, exgc53 as T53, exgc54 as X54, exgc55 as X55, exgc66 as Q66

ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / "results" / "EX-GC67"; Nf = G.Nf
GRID = {"base": dict(n=49, m=0.6, sig=5.0, sep=14, T=8.0), "fine": dict(n=73, m=0.4, sig=7.5, sep=21, T=12.0)}


def setup(V, kscale, g):
    n, m, sig, sep = g["n"], g["m"], g["sig"], g["sep"]; c = n // 2; k0 = np.sign(V) * S.k_for_v(abs(V), m, 0.0)
    p1, _, _ = S.packet_k(n, m, 0.0, (c, c - sep // 2, c), sig, (k0, 0, 0)); p2, _, _ = S.packet_k(n, m, 0.0, (c, c + sep - sep // 2, c), sig, (k0, 0, 0))
    p0, _, _ = S.packet_k(n, m, 0.0, (c, c - sep // 2, c), sig, (0, 0, 0)); kap = kscale * 4 * np.pi * sep * 0.01 / float(G.charge(p0, np.ones((n, n, n)), m, 0.0).sum())
    return p1, p2, kap, m, c


def run_pair(V, rule, kscale, lam, grid, dt=0.1):
    g = GRID[grid]; n, T = g["n"], g["T"]; p1, p2, kap, m, c = setup(V, kscale, g)
    out = dict(V=V, rule=rule, kscale=kscale, lam=lam, grid=grid, dt=dt, kappa=kap, runs={})
    for lab, ps in (("pair", [p1, p2]), ("one", [p1])):
        t0 = time.time(); f, gg, info = S.initial_field(ps, [m] * len(ps), 0.0, kap, n, c, V); N = Nf(f); z = np.zeros((3, n, n, n))
        if lab == "pair":
            out["Nmin"] = float(np.min(N))
        if rule == "P":
            j0 = X54.source(ps, N, [m] * len(ps), "P"); B, gB = X54.initial_shift(j0, kap, lam, n, V)
            _, hist = X54.evolve(ps, [m] * len(ps), f, gg, B, gB, kap, lam, T, dt, "P")
        else:
            j0 = sum(Q66.coupling(p, N, m, z, rule)[1] for p in ps); B, gB = X54.initial_shift(j0, kap, lam, n, V)
            _, h = X55.evolve(ps, [m] * len(ps), f, gg, B, gB, kap, lam, T, dt, rule); hist = [(x["t"], x["Py"]) for x in h]
        out["runs"][lab] = dict(t=[x[0] for x in hist], Py=[x[1] for x in hist], wall=time.time() - t0)
        print("67 %s %s V %.2f k %.3f lam %.2f %s %.0fs" % (grid, rule, V, kscale, lam, lab, time.time() - t0), flush=True)
    t = np.array(out["runs"]["pair"]["t"]); P1 = np.array([p[0] for p in out["runs"]["pair"]["Py"]]) - np.array([p[0] for p in out["runs"]["one"]["Py"]])
    out["F1"] = float(np.polyfit(t, P1, 2)[1]); return out


def part_C2():
    res = {}
    for gname, g in GRID.items():
        p1, p2, kap, m, c = setup(0.0, 0.5, g); f, gg, info = S.initial_field([p1, p2], [m, m], 0.0, kap, g["n"], c, 0.0); N = Nf(f)
        mid = (c, c, c); res[gname] = dict(phi_mid=float(1 - N[mid]), Nmin=float(N.min()), kappa=kap)    # midpoint between the packets
    res["ratio_mid"] = res["fine"]["phi_mid"] / res["base"]["phi_mid"]; return res


K3 = 1 / 3
JOBS = {"PN2_L426_k3_2": (0.2, "PN2", K3, 4.26, "base"), "PN2_L426_k3_0": (0.0, "PN2", K3, 4.26, "base"),
        "P_L4_k3_0": (0.0, "P", K3, 4.0, "base"), "P_L4_k3_2": (0.2, "P", K3, 4.0, "base"),
        "P_L426_k3_2": (0.2, "P", K3, 4.26, "base"), "P_L426_k3_0": (0.0, "P", K3, 4.26, "base"),
        "P_L4_shal_3": (0.3, "P", 0.5, 4.0, "base"), "PN2_L426_shal_3": (0.3, "PN2", 0.5, 4.26, "base"), "PN2_L426_shal_0": (0.0, "PN2", 0.5, 4.26, "base"),
        "L0_shal_2": (0.2, "P", 0.5, 0.0, "base"), "P_L4_shal_2": (0.2, "P", 0.5, 4.0, "base"),
        "F_P_L4_shal_0": (0.0, "P", 0.5, 4.0, "fine"), "F_P_L4_shal_2": (0.2, "P", 0.5, 4.0, "fine"), "F_L0_shal_2": (0.2, "P", 0.5, 0.0, "fine")}


def save(name, res, t0):
    res["_meta"] = dict(wall_s=time.time() - t0, platform=platform.platform(), python=platform.python_version(), numpy=np.__version__)
    (OUT / f"EX-GC67_{name}.json").write_text(json.dumps(res, indent=1, default=float))


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True); job = sys.argv[1]; t0 = time.time()
    if job == "C2":
        save(job, part_C2(), t0)
    else:
        V, rule, k, lam, grid = JOBS[job]; save(job, run_pair(V, rule, k, lam, grid), t0)
