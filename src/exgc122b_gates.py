"""EX-GC122 Stage 1b gates C1b and C2b for the marked-worldline engine exgc122b_nb
(EXPLORATORY; CVM, our construction).

C2b: exact detailed balance of the full target exp(-S - Mc X) over (triangulation,
worldline) pairs on a T = 3 system, with all six move types (five geometry moves with
the worldline restrictions, plus the particle move). Macrostate i = (N0, N3, X). For
every pair of states i, j linked by a move type a with reverse type b,
    H_j / H_i = (<c_a(i->j)>_i / m_a) / (<c_b(j->i)>_j / m_b) * exp(-(S_j - S_i)),
where c are exact counts of valid moves from enumeration (engine dry runs) and m the
number of proposals representing one distinct move (1, 1, 2, 3, 2, 1). This is a
property of the target alone, so it tests every acceptance ratio, the worldline
restrictions and the dX bookkeeping together. Flux balance as in Stage 1a.
Pass: chi^2 <= dof + 2 sqrt(2 dof) for each relation family; a relation is used when both
states have >= 2000 histogram samples and >= 200 enumerations, and the summed move counts
are >= 200 on both sides (set after a 20-chain pilot in which states with ~4 enumerations
gave log-of-small-count bias); jackknife errors over chains.
C1b: check_nb, check_manifold and worldline integrity at the end of every chain, and
along a T = 8 run with Mc = 0.3 (every 1e5 moves for 3e6 moves).

Usage: python src/exgc122b_gates.py   (writes results/EX-GC122/stage1b/gates.json)
"""
import json
import math
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exgc122_cdt import check_manifold  # noqa: E402

C2 = dict(T=3, k0=1.0, k3=1.15, eps=0.005, nbar=55, Mc=0.3)
NCHAIN, NMOV, BURN, CNT_EVERY, SEED = 80, 2_000_000, 20_000, 50, 9200
MULT = (1, 1, 2, 3, 2, 1)
FAM = (("26/62", 0, 1, (1, 4)), ("23/32", 2, 3, (0, 1)), ("44", 4, 4, (0, 0)), ("particle", 5, 5, (0, 0)))
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "EX-GC122", "stage1b")


def chain(seed):
    from exgc122b_nb import build, to_py, check_nb, place_worldline
    g = build(C2["T"], 4096, 1024, C2["k0"], C2["k3"], C2["eps"], C2["nbar"], seed)
    g.run(BURN)
    assert place_worldline(g, np.random.default_rng(seed))
    g.Mc = C2["Mc"]
    g.run(BURN)
    H, cnt, flux = {}, {}, {}
    o0 = np.zeros(CNT_EVERY, np.int64)
    o3 = np.zeros(CNT_EVERY, np.int64)
    ox = np.zeros(CNT_EVERY, np.int64)
    c = np.zeros((6, 65), np.int64)
    prev = (g.N0, g.N3, g.Xsum())
    for blk in range(NMOV // CNT_EVERY):
        g.enum(c)
        cur = (g.N0, g.N3, g.Xsum())
        s = cnt.get(cur)
        if s is None:
            cnt[cur] = [1, c.copy()]
        else:
            s[0] += 1
            s[1] += c
        g.run_trace(CNT_EVERY, o0, o3, ox)
        for a, b, x in zip(o0.tolist(), o3.tolist(), ox.tolist()):
            cur = (a, b, x)
            if cur != prev:
                flux[(prev, cur)] = flux.get((prev, cur), 0) + 1
                prev = cur
            H[cur] = H.get(cur, 0) + 1
    bad = dict(nb=int(check_nb(g)), man=check_manifold(to_py(g)), wl=int(g.wl_ok()))
    sk = lambda k: ",".join(map(str, k))
    return dict(H={sk(k): v for k, v in H.items()},
                cnt={sk(k): [v[0], v[1][:, 16:49].tolist()] for k, v in cnt.items()},
                flux={sk(a) + "|" + sk(b): v for (a, b), v in flux.items()},
                c1=bad if (bad["nb"] or bad["man"] or bad["wl"]) else None,
                acc=g.acc.tolist())


def S(n0, n3, x):
    return -C2["k0"] * n0 + C2["k3"] * n3 + C2["eps"] * (n3 - C2["nbar"]) ** 2 + C2["Mc"] * x


def key(s):
    return tuple(int(x) for x in s.split(","))


def analyse(res):
    nc = len(res)
    Hs = [{key(k): v for k, v in r["H"].items()} for r in res]
    Cs = [{key(k): (v[0], np.array(v[1])) for k, v in r["cnt"].items()} for r in res]  # dX index offset 16
    Htot = {}
    for h in Hs:
        for k, v in h.items():
            Htot[k] = Htot.get(k, 0) + v
    out = {}
    for name, a, b, d in FAM:
        rows = []
        for i in sorted(Htot):
            if Htot[i] < 2000:
                continue
            for k in range(-16, 17):
                if a == b and k <= 0:
                    continue
                j = (i[0] + d[0], i[1] + d[1], i[2] + k)
                if Htot.get(j, 0) < 2000:
                    continue

                def stat(skip):
                    hi = sum(h.get(i, 0) for c, h in enumerate(Hs) if c != skip)
                    hj = sum(h.get(j, 0) for c, h in enumerate(Hs) if c != skip)
                    ni, si, nj, sj = 0, 0, 0, 0
                    for c, C in enumerate(Cs):
                        if c == skip:
                            continue
                        if i in C:
                            ni += C[i][0]
                            si += C[i][1][a, k + 16]
                        if j in C:
                            nj += C[j][0]
                            sj += C[j][1][b, -k + 16]
                    if skip < 0 and (ni < 200 or nj < 200 or si < 200 or sj < 200):
                        return None
                    if hi == 0 or hj == 0 or si == 0 or sj == 0:
                        return None
                    lhs = math.log(hj / hi)
                    rhs = math.log((si / ni / MULT[a]) / (sj / nj / MULT[b])) - (S(*j) - S(*i))
                    return lhs - rhs
                full = stat(-1)
                if full is None:
                    continue
                jk = [stat(c) for c in range(nc)]
                if any(x is None for x in jk):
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
    F = {}
    for r in res:
        for k, v in r["flux"].items():
            s1, s2 = k.split("|")
            F[(key(s1), key(s2))] = F.get((key(s1), key(s2)), 0) + v
    zs = []
    for (p, q), v in F.items():
        if p < q:
            w = F.get((q, p), 0)
            if v + w >= 100:
                zs.append((v - w) / math.sqrt(v + w))
    zs = np.array(zs)
    dof = len(zs)
    chi2 = float((zs ** 2).sum())
    out["flux"] = dict(dof=dof, chi2=chi2, bound=dof + 2 * math.sqrt(2 * dof),
                       maxabsz=float(np.abs(zs).max()), passed=bool(chi2 <= dof + 2 * math.sqrt(2 * dof)))
    return out


def c1_run():
    from exgc122b_nb import build, to_py, check_nb, place_worldline
    g = build(8, 40000, 10000, 3.0, 1.0, 0.002, 3000, 7)
    g.run(1_000_000)
    assert place_worldline(g, np.random.default_rng(7))
    g.Mc = 0.3
    fails = []
    for k in range(30):
        g.run(100_000)
        b = (int(check_nb(g)), check_manifold(to_py(g)), int(g.wl_ok()))
        if b[0] or b[1] or b[2]:
            fails.append((k, b))
    return dict(moves=3_000_000, checks=30, fails=fails, N0=int(g.N0), N3=int(g.N3),
                acc=(g.acc[:, 1] / np.maximum(g.acc[:, 0], 1)).tolist())


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    t0 = time.time()
    nw = int(os.environ.get("MODELG_WORKERS", "4"))
    with Pool(nw) as p:
        fut = p.apply_async(c1_run)
        res = p.map(chain, [SEED + s for s in range(NCHAIN)])
        c1 = fut.get()
    wall = time.time() - t0
    an = analyse(res)
    out = dict(engine="exgc122b_nb", params=C2, nchain=NCHAIN, nmov=NMOV, cnt_every=CNT_EVERY, burn=BURN,
               c2=an, c1=c1, c1_chain_final_fails=[r["c1"] for r in res if r["c1"]],
               acc_total=np.sum([r["acc"] for r in res], 0).tolist(),
               wall_s=wall, workers=nw, core_h_upper=wall * nw / 3600,
               platform=dict(python=sys.version.split()[0], numpy=np.__version__, os=sys.platform))
    with open(os.path.join(OUT, "gates.json"), "w") as f:
        json.dump(out, f, indent=1, default=lambda o: list(o) if isinstance(o, tuple) else str(o))
    for k in ("26/62", "23/32", "44", "particle", "flux"):
        a = an[k]
        print(k, "dof", a["dof"], "chi2 %.1f bound %.1f max|z| %s pass %s" % (a["chi2"], a["bound"], a["maxabsz"], a["passed"]))
    print("C1:", c1["fails"], out["c1_chain_final_fails"], "wall %.0f s" % wall)
