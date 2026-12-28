"""Supplemental late-window comparison on the smaller graphs."""
from exgc225_scores import np,json,OUT,rate,onset

ds = [np.load(OUT/f"extended_s{s}.npz") for s in range(8)]
levels = ds[0]["levels"]
report = dict(levels=levels.tolist(),drift=float(max(d["drift"] for d in ds)),
              norm=float(max(d["norm"] for d in ds)),
              match=float(max(abs(np.diff(np.split(d["H"],2),axis=0)).max() for d in ds)))
for win in [(60,120),(120,180),(180,240),(120,240)]:
    x = rate(np.stack([d["growth"] for d in ds]),*win)
    group = {}
    for label,r in zip(("phase","density"),np.hsplit(x,2)):
        group[label] = dict(onset=onset(r),above=(r>.05).sum(0).tolist(),
                            medians=np.median(r,0).tolist())
        print(win,label,onset(r),(r>.05).sum(0),np.median(r,0).round(3))
    report[str(win)] = group
(OUT/"extended.json").write_text(json.dumps(report,indent=1)+"\n")
