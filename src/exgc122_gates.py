"""EX-GC122 Stage 1a gates C1 and C2 (EXPLORATORY; CVM, our construction).

C1: manifold checks (check_manifold) along a run from the minimal start at T = 8.
C2: detailed balance on a T = 3 system, by exact enumeration of valid moves.
  For macrostates i = (N0, N3) and j = i + (1, 4) linked by (2,6)/(6,2), the target
  exp(-S) over triangulations requires
      H_j / H_i = <n26>_i / <n62>_j * exp(-(S_j - S_i)),
  where H is the sampled macrostate histogram and <n..> are exact counts of valid moves
  averaged over the sampled configurations in that macrostate. Likewise for (2,3)/(3,2)
  with j = i + (0, 1). This tests the selection factors and acceptance ratios against
  the target, not only reversibility. A second check is flux balance: accepted
  transitions i -> j and j -> i must be equal up to noise.
  Pass (pre-run note): for each relation, chi^2 over macrostate pairs (>= 2000 samples in
  each state) is within dof + 2 sqrt(2 dof); errors by jackknife over 20 independent chains;
  10^7 moves in total.

Usage: python src/exgc122_gates.py   (writes results/EX-GC122/gates.json)
"""
import json
import math
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exgc122_cdt import CDT, check_manifold, count_moves  # noqa: E402

C2 = dict(T=3, k0=1.0, k3=1.15, eps=0.005, nbar=55)
NCHAIN = 20
NMOV = 500_000
BURN = 20_000
CNT_EVERY = 50
# numba-engine gate of record (pre-run note): 40 chains x 2e6 moves, counts every 500 moves
NCHAIN_NB = 40
NMOV_NB = 2_000_000
CNT_EVERY_NB = 500
SEED_NB = 7000


def chain(seed):
    g = CDT(C2["T"], seed=seed, k0=C2["k0"], k3=C2["k3"], eps=C2["eps"], nbar=C2["nbar"])
    g.run(BURN)
    H = {}
    cnt = {}
    flux = {}
    rng = g.rng
    ms = (g.m26, g.m62, g.m23, g.m32, g.m44)
    prev = (g.N0, g.N3)
    for k in range(NMOV):
        ms[int(rng.random() * 5)]()
        cur = (len(g.verts), len(g.allt))
        if cur != prev:
            key = (prev, cur)
            flux[key] = flux.get(key, 0) + 1
            prev = cur
        H[cur] = H.get(cur, 0) + 1
        if k % CNT_EVERY == 0:
            c = count_moves(g)
            s = cnt.get(cur)
            if s is None:
                cnt[cur] = [1, *c]
            else:
                s[0] += 1
                for i in range(4):
                    s[i + 1] += c[i]
    bad = check_manifold(g)
    return dict(H={f"{a},{b}": v for (a, b), v in H.items()},
                cnt={f"{a},{b}": v for (a, b), v in cnt.items()},
                flux={f"{a[0]},{a[1]},{b[0]},{b[1]}": v for (a, b), v in flux.items()},
                c1=bad)


def chain_nb(seed):
    """Same as chain(), for the numba production engine (exgc122_nb)."""
    import numpy as np
    from exgc122_nb import build, to_py
    g = build(C2["T"], 4096, 1024, C2["k0"], C2["k3"], C2["eps"], C2["nbar"], seed)
    g.run(BURN)
    H, cnt, flux = {}, {}, {}
    o0 = np.zeros(CNT_EVERY_NB, np.int64)
    o3 = np.zeros(CNT_EVERY_NB, np.int64)
    prev = (g.N0, g.N3)
    for blk in range(NMOV_NB // CNT_EVERY_NB):
        c = count_moves(to_py(g))
        cur = (g.N0, g.N3)
        s = cnt.get(cur)
        if s is None:
            cnt[cur] = [1, *c]
        else:
            s[0] += 1
            for i in range(4):
                s[i + 1] += c[i]
        g.run_trace(CNT_EVERY_NB, o0, o3)
        for a, b in zip(o0.tolist(), o3.tolist()):
            cur = (a, b)
            if cur != prev:
                key = (prev, cur)
                flux[key] = flux.get(key, 0) + 1
                prev = cur
            H[cur] = H.get(cur, 0) + 1
    bad = check_manifold(to_py(g))
    return dict(H={f"{a},{b}": v for (a, b), v in H.items()},
                cnt={f"{a},{b}": v for (a, b), v in cnt.items()},
                flux={f"{a[0]},{a[1]},{b[0]},{b[1]}": v for (a, b), v in flux.items()},
                c1=bad)


def S(n0, n3):
    return -C2["k0"] * n0 + C2["k3"] * n3 + C2["eps"] * (n3 - C2["nbar"]) ** 2


def key(s):
    return tuple(int(x) for x in s.split(","))


def analyse(res):
    """Detailed-balance statistics with jackknife errors over chains."""
    nc = len(res)
    Hs = [{key(k): v for k, v in r["H"].items()} for r in res]
    Cs = [{key(k): v for k, v in r["cnt"].items()} for r in res]
    Htot = {}
    for h in Hs:
        for k, v in h.items():
            Htot[k] = Htot.get(k, 0) + v
    out = {}
    for name, d, ia, ib in (("26/62", (1, 4), 1, 2), ("23/32", (0, 1), 3, 4)):
        rows = []
        for i in sorted(Htot):
            j = (i[0] + d[0], i[1] + d[1])
            if Htot.get(i, 0) < 2000 or Htot.get(j, 0) < 2000:
                continue

            def stat(skip):
                hi = sum(h.get(i, 0) for c, h in enumerate(Hs) if c != skip)
                hj = sum(h.get(j, 0) for c, h in enumerate(Hs) if c != skip)
                ni = [0, 0]
                nj = [0, 0]
                for c, C in enumerate(Cs):
                    if c == skip:
                        continue
                    if i in C:
                        ni[0] += C[i][0]
                        ni[1] += C[i][ia]
                    if j in C:
                        nj[0] += C[j][0]
                        nj[1] += C[j][ib]
                if hi == 0 or hj == 0 or ni[1] == 0 or nj[1] == 0:
                    return None
                lhs = math.log(hj / hi)
                rhs = math.log((ni[1] / ni[0]) / (nj[1] / nj[0])) - (S(*j) - S(*i))
                return lhs - rhs
            full = stat(-1)
            jk = [stat(c) for c in range(nc)]
            if full is None or any(x is None for x in jk):
                continue
            jk = np.array(jk)
            err = math.sqrt((nc - 1) / nc * ((jk - jk.mean()) ** 2).sum())
            rows.append(dict(i=i, j=j, Hi=Htot[i], Hj=Htot[j], dlog=full, err=err, z=full / err))
        z = np.array([r["z"] for r in rows])
        dof = len(z)
        chi2 = float((z ** 2).sum())
        out[name] = dict(rows=rows, dof=dof, chi2=chi2, bound=dof + 2 * math.sqrt(2 * dof),
                         maxabsz=float(np.abs(z).max()) if dof else None,
                         passed=bool(dof > 0 and chi2 <= dof + 2 * math.sqrt(2 * dof)))
    # flux balance
    F = {}
    for r in res:
        for k, v in r["flux"].items():
            a = key(k)
            F[(a[:2], a[2:])] = F.get((a[:2], a[2:]), 0) + v
    zs = []
    for (a, b), v in F.items():
        if a < b:
            w = F.get((b, a), 0)
            if v + w >= 100:
                zs.append((v - w) / math.sqrt(v + w))
    zs = np.array(zs)
    dof = len(zs)
    chi2 = float((zs ** 2).sum())
    out["flux"] = dict(dof=dof, chi2=chi2, bound=dof + 2 * math.sqrt(2 * dof),
                       maxabsz=float(np.abs(zs).max()), passed=bool(chi2 <= dof + 2 * math.sqrt(2 * dof)))
    return out


def c1_run():
    """C1 along a growing run at T = 8: check every 1e5 moves for 3e6 moves."""
    g = CDT(8, seed=7, k0=3.0, k3=1.0, eps=0.002, nbar=3000)
    fails = []
    for k in range(30):
        g.run(100_000)
        b = check_manifold(g)
        if b:
            fails.append((k, b))
    return dict(moves=3_000_000, checks=30, fails=fails, final=g.counts(),
                acc={m: v[1] / max(v[0], 1) for m, v in g.acc.items()})


def main_nb():
    """Gate of record for the production (numba) engine: C2 plus C1 at the end of each chain."""
    t0 = time.time()
    nw = int(os.environ.get("MODELG_WORKERS", "4"))
    with Pool(nw) as p:
        res = p.map(chain_nb, [SEED_NB + s for s in range(NCHAIN_NB)])
    wall = time.time() - t0
    an = analyse(res)
    out = dict(engine="exgc122_nb", params=C2, nchain=NCHAIN_NB, nmov=NMOV_NB, cnt_every=CNT_EVERY_NB,
               burn=BURN, c2=an, c1_chain_final_fails=[r["c1"] for r in res if r["c1"]],
               wall_s=wall, workers=nw, core_h_upper=wall * nw / 3600,
               platform=dict(python=sys.version.split()[0], numpy=np.__version__, os=sys.platform))
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "EX-GC122", "gates_nb.json")
    with open(fn, "w") as f:
        json.dump(out, f, indent=1, default=lambda o: list(o) if isinstance(o, tuple) else str(o))
    for k in ("26/62", "23/32", "flux"):
        a = an[k]
        print(k, "dof", a["dof"], "chi2 %.1f bound %.1f max|z| %.2f pass %s" % (a["chi2"], a["bound"], a["maxabsz"], a["passed"]))
    print("C1 fails:", out["c1_chain_final_fails"], "wall %.0f s" % wall)


if __name__ == "__main__" and "--nb" in sys.argv:
    main_nb()
elif __name__ == "__main__":
    t0 = time.time()
    nw = int(os.environ.get("MODELG_WORKERS", "4"))
    with Pool(nw) as p:
        fut = p.apply_async(c1_run)
        res = p.map(chain, [20261206 + s for s in range(NCHAIN)])
        c1 = fut.get()
    wall = time.time() - t0
    an = analyse(res)
    c1_chain_fails = [r["c1"] for r in res if r["c1"]]
    out = dict(params=C2, nchain=NCHAIN, nmov=NMOV, burn=BURN, c2=an, c1=c1,
               c1_chain_final_fails=c1_chain_fails, wall_s=wall, workers=nw,
               core_h_upper=wall * nw / 3600,
               platform=dict(python=sys.version.split()[0], numpy=np.__version__, os=sys.platform))
    os.makedirs(os.path.join(os.path.dirname(__file__), "..", "results", "EX-GC122"), exist_ok=True)
    fn = os.path.join(os.path.dirname(__file__), "..", "results", "EX-GC122", "gates.json")
    with open(fn, "w") as f:
        json.dump(out, f, indent=1, default=lambda o: list(o) if isinstance(o, tuple) else str(o))
    for k in ("26/62", "23/32", "flux"):
        a = an[k]
        print(k, "dof", a["dof"], "chi2 %.1f bound %.1f max|z| %.2f pass %s" % (a["chi2"], a["bound"], a["maxabsz"], a["passed"]))
    print("C1 fails:", c1["fails"], c1_chain_fails, "final", c1["final"])
    print("wall %.0f s" % wall)
