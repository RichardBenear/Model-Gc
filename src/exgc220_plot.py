"""Plot measured frequencies against inverse wavelength."""
from exgc220 import OUT, json, np, SIZES
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

groups = json.loads((OUT/"scores.json").read_text())["groups"]
fig,axes = plt.subplots(2,2,figsize=(10,7),sharex=True,sharey=True,layout="constrained")
for col in range(2):
    for row,what in enumerate(("peak","center")):
        ax = axes[row,col]
        for n,color,mark in zip(SIZES,("#aa4614","#1264a3","#008366"),("o","s","^")):
            g = [r for r in groups if r["n"]==n and r["j"]//4==col]
            x = 1/np.array([r["wave"] for r in g])
            y = np.array([r[what] for r in g])
            if n==256:
                ax.plot(x,y[0]*x/x[0],"--",color="#777777",label="Constant speed")
            ax.plot(x,y,marker=mark,lw=1.8,color=color,label=f"{n:,} sites")
        ax.grid(alpha=.2)
        ax.spines[["right","top"]].set_visible(False)
        if not col:
            ax.set_ylabel(("Peak frequency","Mean frequency")[row])
        if not row:
            ax.set_title(("Small disturbance (0.06 rad)","Large disturbance (0.60 rad)")[col],weight="bold")
        else:
            ax.set_xlabel("Inverse wavelength (cycles per length unit)")
axes[0,0].legend(frameon=False,fontsize=9)
fig.savefig(OUT/"dispersion.png",dpi=155)
