"""Reduce EX-GC223 trials. An infeasible energy match counts as a failure."""
from exgc223 import OUT,base,BITS,np,json


def load(s,t,dt=.02):
    return json.loads((OUT/f"s{s}_{t}_{dt:.2f}.json").read_text())


def main():
    report = {}
    allrows = []
    for t in (20,40):
        runs = [load(s,t) for s in range(8)]
        half = load(0,t,.01)
        allrows.extend([r for d in runs+[half] for r in d.values() if r])
        for j in (0,1):
            group = report[f"{t}_{j}"] = {}
            for k in runs[0]:
                if not k.startswith(f"{j}_"):
                    continue
                vals = [d[k] for d in runs if d[k]]
                rec = dict(valid=len(vals),**{f:sum(r[f] for r in vals) for f in ("ok","micro","correct")})
                for f in ("error","ratio","factor"):
                    rec[f] = float(np.median([r[f] for r in vals])) if vals else None
                rec["half"] = {f:[a[f] if a else None for a in (runs[0][k],half[k])]
                               for f in ("ok","micro","ratio")}
                group[k[2:]] = rec
            if t==40:
                baseline = []
                for s in range(8):
                    d = np.load(base.OUT/f"s{s}_0.02.npz")
                    col = s%4+4*j
                    baseline.append(float(-d["h1"][-1,16+col]/d["h0"][0,col]))
                group["scrambleRatios"] = baseline
            for method in ("phase","joint"):
                for f in ("ok","micro"):
                    group[method+"_"+f] = next((b for b in BITS if
                        all(group[method+str(h)][f]>=7 for h in BITS if h>=b)),None)
    report["checks"] = {k:max(v[k] for v in allrows) for k in ("gap","drift","norm")}
    print(report["checks"])
    for k in report["20_0"]:
        print(k,*(str(g[k]["ok"])+'/'+str(g[k]["micro"]) if isinstance(g[k],dict)
                  else g[k] for name,g in report.items() if name!="checks"))
    (OUT/"scores.json").write_text(json.dumps(report,indent=1,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
