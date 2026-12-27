"""Post hoc refinement; retain separate primary scores."""
from exgc223_scores import OUT,load,np,json

data = {}
for T in (20,40):
    raw = [{**load(s,T),**json.loads((OUT/"extra"/f"s{s}_{T}_0.02.json").read_text())}
           for s in range(8)]
    for j in range(2):
        for method in ("phase","joint"):
            prefix = str(j)+"_"+method
            bits = sorted(int(k[len(prefix):]) for k in raw[0]
                          if k.startswith(prefix) and k[len(prefix):].isdigit())
            group = {}
            for b in bits:
                rows = [r[prefix+str(b)] for r in raw]
                valid = [r for r in rows if r]
                assert all(r["gap"]<1e-9 and r["drift"]<.003 and r["norm"]<1e-9 for r in valid)
                group[b] = dict(valid=len(valid),**{f:sum(r[f] for r in valid) for f in ("ok","micro")})
            thresholds = {f:next((b for b in bits if all(group[h][f]>=7 for h in bits if h>=b)),None)
                          for f in ("ok","micro")}
            data[f"{T}_{j}_{method}"] = dict(counts=group,thresholds=thresholds)
            print(T,j,method,thresholds," ".join(f"{b}:{v['ok']}/{v['micro']}" for b,v in group.items()))
(OUT/"refined.json").write_text(json.dumps(data,indent=1)+"\n")
