"""EX-GC122 Stage 1b gate C2p: the particle move alone on frozen triangulations
(EXPLORATORY; CVM, our construction).

Gate of record (deterministic): build the exact particle-move transition matrix
P(x, y) = (1/T)(1/deg_s(x_s)) min(1, exp(logr)) from the engine's own pm_logr (the code path
pm uses) over all valid worldlines, and require |log(pi_x P_xy) - log(pi_y P_yx)| < 1e-9 for
every allowed pair, every allowed move having an allowed reverse, and rows of P summing to <= 1.
Secondary (statistical, recorded only):

For a fixed triangulation the target over worldlines is exactly pi(w) ~ exp(-Mc X(w)).
All valid worldlines (one vertex per slice, consecutive vertices linked, closed) are
enumerated; the histogram of 4e6 particle moves (recorded every 4 moves) is compared with pi
by chi^2 with dof = #worldlines - 1, errors from 20 batch means (autocorrelation-safe).
Statistical secondary: chi^2 vs dof + 3 sqrt(2 dof). 6 triangulations (T = 3 and T = 4).
Usage: python src/exgc122b_gate_p.py  (writes results/EX-GC122/stage1b/gate_p.json)
"""
import itertools, json, math, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exgc122b_nb import build, place_worldline  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "EX-GC122", "stage1b")
NMOV, REC, NB = 4_000_000, 4, 20


def one(T, seed, Mc):
    g = build(T, 4096, 1024, 1.0, 1.15, 0.005, 18 * T, seed)
    g.run(50_000)
    assert place_worldline(g, np.random.default_rng(seed))
    g.Mc = Mc
    out = np.zeros(4096, np.int32)
    sl = [[int(v) for v in g.vlist[:g.N0] if g.vtime[v] == t] for t in range(T)]
    up = {}
    for v in itertools.chain(*sl):
        c = g.nbr_dt(v, 1, out)
        up[v] = set(out[:c].tolist())
    W = [w for w in itertools.product(*sl) if all(w[(t + 1) % T] in up[w[t]] for t in range(T))]
    # exact detailed balance from the engine's acceptance code
    idx0 = {w: i for i, w in enumerate(W)}
    save = g.wl.copy()
    P = {}
    rowsum = []
    for w in W:
        g.wl[:] = w
        tot = 0.0
        for s in range(T):
            dv = g.snb(w[s], out)
            for k in range(dv):
                lr = g.pm_logr(s, k)
                if lr == -np.inf:
                    continue
                y = list(w)
                y[s] = int(g.pbuf[501])
                pr = (1.0 / T) * (1.0 / dv) * min(1.0, math.exp(lr))
                P[(w, tuple(y))] = pr
                tot += pr
        rowsum.append(tot)
    Xd = {}
    for w in W:
        g.wl[:] = w
        Xd[w] = g.Xsum()
    db = []
    miss = 0
    for (x, y), pxy in P.items():
        pyx = P.get((y, x))
        if pyx is None:
            miss += 1
            continue
        db.append(abs((-Mc * Xd[x] + math.log(pxy)) - (-Mc * Xd[y] + math.log(pyx))))
    exact = dict(pairs=len(P), missing_reverse=miss, max_dev=max(db), max_rowsum=max(rowsum),
                 passed=bool(miss == 0 and max(db) < 1e-9 and max(rowsum) <= 1 + 1e-12))
    g.wl[:] = save
    X = []
    for w in W:
        g.wl[:] = w
        X.append(g.Xsum())
    g.wl[:] = save
    X = np.array(X, float)
    pi = np.exp(-Mc * (X - X.min()))
    pi /= pi.sum()
    idx = {w: i for i, w in enumerate(W)}
    H = np.zeros((NB, len(W)))
    per = NMOV // REC // NB
    for b in range(NB):
        for _ in range(per):
            g.runp(REC)
            H[b, idx[tuple(int(x) for x in g.wl)]] += 1
    f = H / per
    m = f.mean(0)
    err = f.std(0, ddof=1) / math.sqrt(NB)
    use = pi * per * NB >= 50
    z = (m[use] - pi[use]) / np.maximum(err[use], 1e-12)
    dof = int(use.sum()) - 1
    chi2 = float((z ** 2).sum())
    return dict(exact=exact, T=T, seed=seed, Mc=Mc, N0=int(g.N0), N3=int(g.N3), n_worldlines=len(W), used=int(use.sum()),
                X_range=[int(X.min()), int(X.max())], chi2=chi2, dof=dof, bound=dof + 3 * math.sqrt(2 * dof),
                maxabsz=float(np.abs(z).max()), stat_passed=bool(chi2 <= dof + 3 * math.sqrt(2 * dof)), passed=exact["passed"],
                acc=float(g.acc[5, 1] / max(g.acc[5, 0], 1)))


if __name__ == "__main__":
    t0 = time.time()
    res = [one(T, s, Mc) for T, s, Mc in ((3, 1, 0.3), (3, 2, 0.6), (3, 3, 0.0), (4, 4, 0.3), (4, 5, 0.6), (4, 6, 1.0))]
    for r in res:
        print(r["exact"], {k: r[k] for k in ("T", "Mc", "n_worldlines", "used", "X_range", "chi2", "dof", "bound", "maxabsz", "stat_passed", "acc")})
    os.makedirs(OUT, exist_ok=True)
    json.dump(dict(runs=res, passed=all(r["passed"] for r in res), wall_s=time.time() - t0,
                   platform=dict(python=sys.version.split()[0], numpy=np.__version__, os=sys.platform)),
              open(os.path.join(OUT, "gate_p.json"), "w"), indent=1)
