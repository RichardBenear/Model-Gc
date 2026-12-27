"""Plot success counts. Columns are the actual tested precisions."""
from exgc223 import OUT,BITS,np,json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

data = json.loads((OUT/"scores.json").read_text())
fig,axes = plt.subplots(2,2,figsize=(10,5.8),layout="constrained")
cmap = LinearSegmentedColormap.from_list("success",["#f6f2ec","#99d8d4","#005366"])
for row,method in enumerate(("phase","joint")):
    for col,field in enumerate(("ok","micro")):
        ax = axes[row,col]
        a = np.array([[data[f"{t}_{j}"][method+str(b)][field] for b in BITS]
                      for j in (0,1) for t in (20,40)])
        ax.imshow(a,cmap=cmap,vmin=0,vmax=8,aspect="auto")
        for (i,k),v in np.ndenumerate(a):
            ax.text(k,i,v,ha="center",va="center",color="white" if v>=6 else "#172e35")
        ax.set_xticks(range(len(BITS)),BITS)
        ax.set_yticks(range(4),["Weak · 20","Weak · 40","Strong · 20","Strong · 40"])
        ax.set_title(("Collective wave","Microscopic state")[col],weight="bold")
        ax.set_xlabel(("Phase bits per site (exact amplitude)","Bits per channel per site (phase and density)")[row])
        ax.tick_params(length=0)
        for s in ax.spines.values():
            s.set_visible(False)
fig.suptitle("Successful reconstructions out of eight networks",weight="bold",fontsize=15)
fig.savefig(OUT/"precision.png",dpi=150)
