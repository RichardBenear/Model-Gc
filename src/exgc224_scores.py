"""Score the frozen forecasts, alternative thresholds and stability rates."""
from exgc224 import OUT,TIMES,grid,np,json


def load(s,dt=.02):
    return json.loads((OUT/f"s{s}_{dt:.2f}.json").read_text())


def threshold(bits,counts,m):
    return next((b for b in bits if all(counts[k]>=m for k in bits if k>=b)),None)


def score(rows,t,j):
    data = [r["results"][str(t)]["cases"][j] for r in rows]
    bits = grid(t,j)
    counts = {k:sum(r.get(str(k),[0,False])[1] for r in data) for k in bits+[0]}
    levels = [threshold(bits,counts,m) for m in (6,7,8)]
    return dict(counts=counts,levels=levels,exact=counts[0],
                perGraph=[threshold(bits,{k:r.get(str(k),[0,False])[1] for k in bits},1) for r in data])


def main():
    rows = [load(s) for s in range(8)]
    half = load(0,.01)
    allr = rows+[half]
    checks = {k:max(a[k] for r in allr for a in r["results"].values())
              for k in ("gap","drift","norm")}
    checks["forward"] = max(r["forwardDrift"] for r in allr)
    t = np.array(TIMES,dtype=float)
    hold = (t!=20)&(t!=40)
    loglaw = 15+14*np.log2(t/20)
    report = dict(checks=checks)
    print(checks)
    for j,label in enumerate(("weak","strong")):
        runs = [score(rows,i,j) for i in TIMES]
        levels = np.array([a["levels"] for a in runs],float)
        y = levels[:,1]
        pred = 1+.7*t if j else np.full_like(t,6.)
        g = np.array([r["growth"] for r in rows])[:,np.array(TIMES)-1,j]
        rate = np.polyfit(t,g.T,1)[0]
        slopes = np.polyfit(t,levels,1)[0]
        fit = np.polyfit(t[:5],y[:5],1)
        error = abs(y-pred)
        summary = dict(pred=pred.tolist(),MAE=error[hold].mean(),maxError=error[hold].max(),
            slope678=slopes.tolist(),earlyFit=fit.tolist(),
            earlyForecast=np.polyval(fit,t[5:]).tolist(),
            earlyMAE=abs(y[5:]-np.polyval(fit,t[5:])).mean(),
            growthMedian=np.median(g,axis=0).tolist(),growthRates=rate.tolist(),
            half={i:[runs[TIMES.index(i)]["perGraph"][0],score([half],i,j)["perGraph"][0],
                     score([half],i,j)["exact"]] for i in (10,30,45)})
        if j:
            summary.update(flatMAE=abs(y[hold]-22).mean(),logMAE=abs(y[hold]-loglaw[hold]).mean(),
                           logMAEpositive=abs(y[hold]-np.maximum(1,loglaw[hold])).mean())
        print(label,summary)
        print([a["levels"] for a in runs],[a["exact"] for a in runs])
        report[label] = dict(summary=summary,delays=dict(zip(TIMES,runs)))
    (OUT/"scores.json").write_text(json.dumps(report,indent=1,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
