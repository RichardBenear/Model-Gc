"""Plot paired medians, variability and time-window sensitivity."""
from exgc225_scores import np,json,OUT,LEVEL,M,WINDOWS
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

scores = json.loads((OUT/"scores.json").read_text())
fig,axes = plt.subplots(2,2,figsize=(10.4,7.6),layout="constrained",sharex=True)
for col,n in enumerate((256,1024)):
    d = scores[str(n)]
    rates = np.array(d["rates"])
    for j,label,color in [(0,"Phase","#106a81"),(M,"Amplitude","#c4581d")]:
        late = rates[-1,:,j:j+M]
        lo,mid,hi = np.percentile(late,[25,50,75],axis=0)
        axes[0,col].fill_between(LEVEL,lo,hi,color=color,alpha=.17)
        axes[0,col].plot(LEVEL,mid,"o-",color=color,ms=4,label=label)
        for k,style in enumerate((":","--","-")):
            frac = (rates[k,:,j:j+M]>.05).mean(0)
            axes[1,col].plot(LEVEL,frac,style,color=color,lw=2,
                             label=str(WINDOWS[k][0])+"–"+str(WINDOWS[k][1]) if j==0 else None)
    axes[0,col].set_title(f"{n:,} sites",weight="bold")
    axes[0,col].axhline(.05,color="#555555",ls="--",lw=.9)
    axes[1,col].axhline(7/8,color="#555555",ls="--",lw=.9)
    axes[1,col].set_xlabel("Equivalent phase spread (radians RMS)")
    axes[1,col].set_yticks([0,.25,.5,.75,1],["0","2","4","6","8"])
    for ax in axes[:,col]:
        ax.legend(loc="upper left" if ax==axes[0,col] else "lower right",frameon=False)
        ax.grid(alpha=.17)
        ax.spines[["top","right"]].set_visible(False)
axes[0,0].set_ylabel("Late growth (doublings per time unit)")
axes[1,0].set_ylabel("Graphs above 0.05 (out of eight)")
fig.suptitle("Microscopic error growth at matched excitation energy",weight="bold",fontsize=15)
fig.savefig(OUT/"onset.png",dpi=155)
