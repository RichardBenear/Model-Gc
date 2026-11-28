"""EX-GC65: 65A in-plane spin miss (hybrid vs PS static fields; frozen-coefficient prediction from probe-weighted gradients, then
Sigma, L, J probe runs); 65B depth vs box for P and D2-E1 with own rest controls. Plan: spec/EX-GC65_plan.md. EXPLORATORY.
Our construction; not LaViolette's Model G and not Chain Theory."""
import json, sys, time, platform, hashlib
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc64 as Q64, exgc63 as Q63, exgc61 as Q61, exgc59 as E59, exgc57 as E57

ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / "results" / "EX-GC65"


def part_A(n, keys, T=10.0, dt=0.1):
    src, kap, N, Nd = E59.source_terms(n); res = dict(n=n, kappa=kap, sites={})
    for s, chi in (("up", E59.UP), ("down", E59.DOWN)):
        src[s]["H"] = src[s]["PS"] - src[s]["P"] + Q63.d2e1(E59.source(n, chi), E59.M)
    B = {(r, s): E59.shift(src[s][r], kap, "zero") for r in ("PS", "H") for s in ("up", "down")}
    for key in keys:
        x0 = E59.pos(n, key); Ns = E59.cut_site(N, x0); row = {}
        for r in ("PS", "H"):
            Bs = {s: E57.sub(B[(r, s)], x0) for s in ("up", "down")}; M = Q61.wgrad(0.5 * (Bs["up"] - Bs["down"])); pred, rot = Q61.pred_xy(M)
            rec = {}
            for s in ("up", "down"):
                pr = Q61.Probe(Ns, E59.probe())
                for _ in range(int(round(T / dt))):
                    pr.step(Bs[s], Bs[s], dt)
                rec[s] = pr.rec
            meas = {k: Q61.odd_rate(rec["up"], rec["down"], off, dt) for k, off in (("S", 0), ("L", 3), ("J", 6))}
            even = {k: abs(Q61.P60.slope((Q61.ang(rec["up"], off) + Q61.ang(rec["down"], off)) / 2 - Q61.ang(rec["up"], off)[0], dt)) for k, off in (("S", 0), ("J", 6))}
            row[r] = dict(M=M.tolist(), pred=pred, rot_only=rot, meas=meas, even=even, rec=rec)
        row["ratio_meas"] = {k: row["H"]["meas"][k] / row["PS"]["meas"][k] for k in ("S", "J")}
        row["ratio_pred"] = {k: row["H"]["pred"][k] / row["PS"]["pred"][k] for k in ("S", "J")}
        res["sites"][key] = row; print("65A", n, key, "meas", row["ratio_meas"], "pred", row["ratio_pred"], flush=True)
    return res


JOBS = {  # name: (V, rule, kscale, n)
    "E_shal_0_49": (0.0, "D2E1", 0.5, 49), "E_deep_0_49": (0.0, "D2E1", 2, 49),
    "P_shal_0_65": (0.0, "P", 0.5, 65), "P_shal_2_65": (0.2, "P", 0.5, 65), "E_shal_0_65": (0.0, "D2E1", 0.5, 65), "E_shal_2_65": (0.2, "D2E1", 0.5, 65),
    "P_deep_0_65": (0.0, "P", 2, 65), "P_deep_2_65": (0.2, "P", 2, 65), "E_deep_0_65": (0.0, "D2E1", 2, 65), "E_deep_2_65": (0.2, "D2E1", 2, 65)}


def save(name, res, t0):
    res["_meta"] = dict(wall_s=time.time() - t0, platform=platform.platform(), python=platform.python_version(), numpy=np.__version__)
    (OUT / f"EX-GC65_{name}.json").write_text(json.dumps(res, indent=1, default=float))


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True); job = sys.argv[1]; t0 = time.time()
    if (OUT / f"SKIP_{job}").exists():
        print('skipped (budget hold)', job); sys.exit(0)
    if job == "A97":
        save(job, part_A(97, ("axis_16", "plane_16")), t0)
    elif job == "A129":
        save(job, part_A(129, ("plane_24",)), t0)
    elif job == "hash":
        save(job, {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted((ROOT / "results/EX-GC64").glob("EX-GC64_[PE]_*.json"))}, t0)
    else:
        V, rule, k, n = JOBS[job]; save(job, Q64.run_pair(V, rule, k, None, 0.1, n=n), t0)
