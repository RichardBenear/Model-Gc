"""Plot one paired realization at full sampling resolution and the probe median."""
from exgc219 import OUT, np, json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

fig, axes = plt.subplots(3,1,figsize=(9,7.7),layout="constrained")
probe = json.loads((OUT/"probe.json").read_text())
for key, color in (("closed","#b6441c"),("periodic","#006b83")):
    a = np.load(OUT/f"n2048_s0_{key}.npz")["trace"]
    for ax,j in zip(axes,(2,3)):
        ax.plot(np.arange(501,601)*.2,a[501:601,0,j],color=color,lw=2,label=key.capitalize())
        ax.set(xlim=(100,120),ylim=(.84,1.01),ylabel="Global order R")
    med = np.median([r[key] for r in probe],axis=0)
    axes[2].plot(med[:,0],med[:,1],color=color,lw=2)
axes[2].set(xlim=(0,4),ylabel="Phase response")
for ax,title in zip(axes,("Each graph’s smoothest mode   /   2,048 sites, seed 0",
                          "Identical cosine start   /   same sites and detuning",
                          "Small pulse near a face   /   median near-face response across four seeds")):
    ax.set_title(title,loc="left",weight="bold",fontsize=12)
    ax.set_xlabel("Model time")
    ax.grid(alpha=.2)
    ax.spines[["right","top"]].set_visible(False)
axes[0].legend(loc="lower right",ncol=2,frameon=False)
fig.savefig(OUT/"boundary.png",dpi=155)
