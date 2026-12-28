"""Post hoc window check. Keep primary scores unchanged."""
from exgc220 import OUT, SIZES, np, json


def windowed(x):
    y = np.hanning(len(x))*(x-x.mean())
    p = abs(np.fft.rfft(y))**2
    p[0] = 0
    p /= p.sum()
    k = int(p.argmax())
    return dict(peak=k/60,center=p@np.arange(len(p))/60,share=p[k-1:k+2].sum())


rows = []
for n in SIZES:
    for s in range(4):
        a = np.load(OUT/f"n{n}_s{s}.npz")["trace"][:-1,0]
        for j in range(8):
            x = a[:,j]
            rows.append(dict(n=n,s=s,j=j,**windowed(x),
                             lateToEarly=np.std(x[-100:])/np.std(x[:100])))
    for j in range(8):
        rr = [r for r in rows if r["n"]==n and r["j"]==j]
        print(n,j,sum(r["share"]>=.4 for r in rr),
              *[round(float(np.median([r[k] for r in rr])),3) for k in ("peak","center","lateToEarly")])
(OUT/"window.json").write_text(json.dumps(rows,indent=1)+"\n")
