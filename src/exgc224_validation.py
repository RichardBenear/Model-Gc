"""Additional graphs, at fixed bit budgets, not a threshold search."""
from exgc224 import OUT,validation_grid,np,json
from exgc224_scores import load

runs = [load(s) for s in range(8,16)]
records = [r["results"][str(t)] for r in runs for t in (30,50)]
report = {"checks":{k:max(row[k] for row in records) for k in ("gap","norm","drift")}}
report["checks"]["forward"] = max(r["forwardDrift"] for r in runs)
for j,key in enumerate(("weak","strong")):
    result = {}
    for t in (30,50):
        cases = [r["results"][str(t)]["cases"][j] for r in runs]
        result[t] = {k:sum(d.get(str(k),[0,False])[1] for d in cases)
                     for k in validation_grid(t,j)+[0]}
    report[key] = result
print(report)
(OUT/"validation.json").write_text(json.dumps(report,indent=1)+"\n")
