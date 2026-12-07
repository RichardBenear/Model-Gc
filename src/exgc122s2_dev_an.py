# EX-GC122 Stage 2 DEVELOPMENT script (not scored; run before the go-ahead, disclosed in spec/EX-GC122_stage2_plan.md). Outputs in results/EX-GC122/stage2/dev/.
import json, numpy as np
d = json.load(open("moves_4000.json")); MS = np.array(d["MS"]); R = d["rec"]
mt = np.array([r["mt"] for r in R]); X = np.array([[r["dN3"], -r["dN0"], r["dq2"], r["dn2"]] for r in R], float)
F = np.array([r["dF"] for r in R])
print("move types", np.bincount(mt, minlength=6))
for cols, nm in (([0,1], "N3,N0"), ([0,1,2], "+q2"), ([0,1,2,3], "+q2+n2")):
    print("==", nm)
    for j, m in enumerate(MS):
        c, *_ = np.linalg.lstsq(X[:, cols], F[:, j], rcond=None)
        res = F[:, j] - X[:, cols] @ c
        print(f"m {m}: coef {np.round(c,4)}  resid sd {res.std():.4f}  raw sd {F[:,j].std():.3f}")
# STr design m=0.2 phys, PV 0.4? use available masses: phys 0.2, PV 0.7, 1.5
def design(ms):
    m, M1, M2 = ms
    A = np.array([[1,1],[M1**2, M2**2]]); a, b = np.linalg.solve(A, [-1, -m**2]); return np.array([1, a, b])
for ms in ((0.2, 0.7, 1.5), (0.2, 0.4, 1.0), (0.4, 0.7, 1.5), (0.2, 1.0, 1.5)):
    idx = [list(MS).index(x) for x in ms]; w = design(ms)
    Fs = F[:, idx] @ w   # STr of F per move
    c, *_ = np.linalg.lstsq(X[:, :2], Fs, rcond=None); res = Fs - X[:, :2] @ c
    c4, *_ = np.linalg.lstsq(X, Fs, rcond=None); res4 = Fs - X @ c4
    # S_eff = -Nf * STr F ; coefficient of -dN0 in STr F is c[1] => S_eff has -k0 dN0 with k0 = -Nf*c[1]... sign: S = -Nf*(a3 dN3 + c1*(-dN0)) => k0_ind = -Nf*c1
    cont = -np.dot(w, np.array(ms))/3
    print(ms, "w", np.round(w,3), "a3,a0-coef", np.round(c,5), "k0_ind/Nf =", round(-c[1],5), "(continuum", round(cont,4), ")", "resid sd", round(res.std(),5), "| 4-term", np.round(c4,5), round(res4.std(),5))
