"""Compute matched fading, graph-energy share changes and numerical checks."""
from exgc221 import OUT, prev, np
import json


def fade(x):
    return x[200:300].std(axis=0)/x[:100].std(axis=0)


def score(d,p=""):
    trace = d[p+"trace"]
    a,b = d[p+"initial"],d[p+"late"]
    x,y = trace[:,0],d["linear"]
    tv = .5*np.abs(a-b).sum(0)
    ans = dict(full=fade(x),linear=fade(y),tv=tv,
               bank0=a[d["bank"]].sum(0),bankLate=b[d["bank"]].sum(0),
               loss=(a-b)[d["bank"]].sum(0),low0=a[d["band"]].sum(0),
               lowLate=b[d["band"]].sum(0),lowLoss=(a-b)[d["band"]].sum(0),
               budget=trace[0,1],drift=abs(trace[:,1]-trace[0,1]).max(0),
               norm=abs(trace[:,2]).max(0),
               corr=np.array([np.corrcoef(xx,yy)[0,1] for xx,yy in zip(x.T,y.T)]))
    assert np.all(np.abs(ans["loss"])<=tv+1e-9)
    return [{key:float(value[j]) for key,value in ans.items()} for j in range(4)]


def main():
    results,medians = {},{}
    checks = dict(archive=[],closure=[],single=[],step=[],drift=[],norm=[])
    for n in prev.SIZES:
        records = []
        for s in range(4):
            name = f"n{n}_s{s}"
            d = np.load(OUT/(name+".npz"))
            old = np.load(prev.OUT/(name+".npz"))["trace"][:,0][:,[0,4]]
            checks["archive"].append(abs(fade(old)-fade(d["trace"][:,0,:2])).tolist())
            checks["closure"].append(float(d["closure"]))
            checks["single"].append(float(fade(d["single"])))
            rows = score(d)
            records.append(rows)
            results[name] = dict(modes=len(d["bank"]),cases=rows)
            allrows = rows.copy()
            if "half_trace" in d:
                half = score(d,"half_")
                results[name]["half"] = half
                checks["closure"].append(float(d["half_closure"]))
                allrows.extend(half)
                checks["step"] = [[abs(a[k]-b[k]) for k in ("full","tv","loss","lowLoss")]
                                  for a,b in zip(rows,half)]
            for k in ("drift","norm"):
                checks[k].append(max(r[k] for r in allrows))
        medians[n] = []
        for j in range(4):
            m = {k:np.median([r[j][k] for r in records]) for k in records[0][j]}
            medians[n].append(m)
            print(n,j,*[f"{m[k]:.4f}" for k in ("full","linear","tv","bank0","bankLate","loss","low0","lowLate","lowLoss","corr")])
    print({k:(np.min(v).item(),np.max(v).item()) for k,v in checks.items()})
    print(checks["step"])
    (OUT/"scores.json").write_text(json.dumps(dict(results=results,medians=medians,
                                                  checks=checks),indent=1,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
