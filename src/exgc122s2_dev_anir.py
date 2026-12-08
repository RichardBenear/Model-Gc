# EX-GC122 Stage 2 DEVELOPMENT script (not scored; run before the go-ahead, disclosed in spec/EX-GC122_stage2_plan.md). Outputs in results/EX-GC122/stage2/dev/.
import json, numpy as np
d = json.load(open("irpilot.json")); MS = d["MS"]; O = d["out"]
m, M1, M2 = MS; a, b = np.linalg.solve([[1,1],[M1**2,M2**2]], [-1, -m**2]); w = np.array([1, a, b]); print("w", w)
F = np.array([o["F"] for o in O]); S = F @ w
N0 = np.array([o["N0"] for o in O]); N3 = np.array([o["N3"] for o in O]); q2 = np.array([o["q2"] for o in O])
K = []; Kb = []
for o in O:
    p = np.array(o["n31"], float)*2  # N2(t) = 2*n31? spatial triangles per slice = number of (3,1) tets = n31 ; keep n31
    p = np.array(o["n31"], float)
    pp = np.roll(p, -1); k = (pp - p)**2/(p + pp); K.append(k.sum()); msk = (p >= 0.05*p.max()) & (pp >= 0.05*p.max()); Kb.append(k[msk].sum())
K = np.array(K); Kb = np.array(Kb)
print("STr F: mean %.3f sd %.3f ; per-mass sd" % (S.mean(), S.std()), F.std(0).round(2))
print("N0 sd", N0.std(), "N3 sd", N3.std(), "K mean/sd", K.mean().round(2), K.std().round(2), "Kb", Kb.mean().round(2), Kb.std().round(2))
for nm, cols in (("N3,N0", [N3, N0]), ("N3,N0,K", [N3, N0, K]), ("N3,N0,Kb", [N3, N0, Kb]), ("N3,N0,q2,Kb", [N3, N0, q2, Kb])):
    X = np.column_stack(cols + [np.ones(len(S))]); c, *_ = np.linalg.lstsq(X, S, rcond=None); r = S - X @ c
    cov = np.linalg.inv(X.T @ X) * r.var() * len(S)/(len(S)-X.shape[1])
    print(nm, "coef", np.round(c[:-1], 5), "se", np.round(np.sqrt(np.diag(cov))[:-1], 5), "resid sd", round(r.std(), 4))
