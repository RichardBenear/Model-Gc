"""EX-GC122 Stage 1b gate C2x: deterministic check of the counted-weight bookkeeping
(EXPLORATORY; CVM, our construction). For random proposals of every move type, the dry-run
dX is compared with the actual change of X = sum_t n(v_t) when the same proposal is accepted
(and N0, N3 changes with the move type). Pass: zero mismatches.
Usage: python src/exgc122b_gate_dx.py  (writes results/EX-GC122/stage1b/gate_dx.json)
"""
import json, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exgc122b_nb import build, place_worldline, INV  # noqa: E402

DN = {0: (1, 4), 1: (-1, -4), 2: (0, 1), 3: (0, -1), 4: (0, 0), 5: (0, 0)}


def one(T, nbar, seed, nprop):
    g = build(T, 8 * nbar, 2 * nbar, 1.0 if T == 3 else 3.0, 1.15 if T == 3 else 1.0, 0.005, nbar, seed)
    g.run(200_000)
    assert place_worldline(g, np.random.default_rng(seed))
    g.Mc = 0.3
    rng = np.random.default_rng(seed + 1)
    tested = np.zeros(6, int)
    bad = []
    for _ in range(nprop):
        m = int(rng.integers(6))
        if m == 1:
            arg = (int(g.vlist[int(rng.integers(g.N0))]),)
        elif m == 5:
            s = int(rng.integers(T))
            arg = (s, int(rng.integers(8)))
        else:
            t = int(g.tlist[int(rng.integers(g.N3))])
            arg = (t, int(rng.integers((1, 1, 4, 6, 3)[m])))
        f = (lambda mode: g.m26(arg[0], False, 0, 0, mode), lambda mode: g.m62(arg[0], mode),
             lambda mode: g.m23(arg[0], arg[1], mode), lambda mode: g.m32(arg[0], arg[1], mode),
             lambda mode: g.m44(arg[0], arg[1], mode), lambda mode: g.pm(arg[0], arg[1], mode))[m]
        dX = f(1)
        if dX == INV:
            continue
        X0, n0, n3, a0 = g.Xsum(), g.N0, g.N3, g.acc[m, 1]
        f(0)
        if g.acc[m, 1] == a0:
            continue
        tested[m] += 1
        if g.Xsum() - X0 != dX or (g.N0 - n0, g.N3 - n3) != DN[m] or g.wl_ok():
            bad.append((m, int(dX), int(g.Xsum() - X0)))
    return dict(T=T, nbar=nbar, accepted_tested=tested.tolist(), mismatches=bad[:20], n_bad=len(bad))


if __name__ == "__main__":
    t0 = time.time()
    res = [one(3, 55, 1, 300_000), one(8, 3000, 2, 300_000), one(16, 8000, 3, 300_000)]
    for r in res:
        print(r)
    out = dict(runs=res, passed=all(r["n_bad"] == 0 for r in res), wall_s=time.time() - t0)
    json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "EX-GC122", "stage1b", "gate_dx.json"), "w"), indent=1)
    print("passed", out["passed"])
