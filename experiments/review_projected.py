"""Review empirical staggered tracks in detector coordinates and native angle cells."""
import csv
from pathlib import Path
import sys
import h5py
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
from observation_audit import BASE, RUNS, TOL, catalog, local
from dfxmproj2layer.projected_tracks import Projection
from dfxmproj2layer.projected_scoring import correspondence, identify

COLORS = {0:"#276bbc", 9:"#dd6024", 13:"#25886f"}
GREY = "#e4e8ee"


def emit(fig, out, name):
    with (out/(name+".png")).open("xb") as file:
        fig.savefig(file, dpi=165, facecolor="white")
    plt.close(fig)


def panel(ax, g, values, title, cmap="viridis", limits=None):
    u, v = g["U"][:], g["V"][:]
    half = g.attrs["pitch_um"]/2
    im = ax.imshow(values.reshape(len(v), len(u)), origin="lower", interpolation="nearest",
                   extent=[u[0]-half,u[-1]+half,v[0]-half,v[-1]+half], cmap=cmap)
    if limits:
        im.set_clim(*limits)
    ax.set(title=title, xlabel="U (µm)", ylabel="v (µm)")
    return im


def example(h, factor, cut):
    g = h[f"inputs/tiltAlt/{factor}x"]
    t = h[f"truth/tiltAlt/{factor}x"]
    cat = g[f"empirical/cut{cut}"]
    obs = Projection((len(g["V"]),len(g["U"])), grid=g["grid"][:], **catalog(cat))
    length, centers = t["footprint_length"][:], t["angular_centers"][:]
    mask = length > TOL
    identity, index, _ = identify(obs, mask, centers)
    group = cat["group"][:]
    _, aligned, _ = correspondence(mask, obs.ray, group, identity)
    projected = np.zeros_like(mask)
    keep = aligned >= 0
    projected[obs.ray[keep], aligned[keep]] = True
    hit = np.zeros_like(mask)
    r, k = np.nonzero(index >= 0)
    hit[r,k] = aligned[index[r,k]] == k
    return g, obs, cat, length, centers, identity, aligned, projected, hit


def masks(h, out):
    g, obs, cat, length, _, identity, aligned, projected, hit = example(h,4,6)
    mask = length > TOL
    fig, axes = plt.subplots(3,4, figsize=(13,12), layout="constrained")
    fig.suptitle("Staggered plates   |   empirical 4 × 4 at 6σ   |   overlapping parent support", fontsize=16)
    active = obs.eligible
    good = (identity >= 0) & (aligned == identity)
    def count(selection):
        return np.bincount(obs.ray[selection], minlength=len(mask))
    for ax, (data, title) in zip(axes[0], [(mask.sum(1),"True parents"),(count(obs.dominant() & (identity >= 0)),
            "Dominant only · detected"),(count(active),"All eligible peaks"),(hit.sum(1),"Correctly tracked")]):
        im = panel(ax, g, data, title, "viridis", (0, mask.sum(1).max()))
    fig.colorbar(im, ax=axes[0], label="Count per site", shrink=.7)
    for ax, (data, title) in zip(axes[1], [(mask.sum(1)-hit.sum(1),"Missed support"),
              (count(active & ~good),"Extra or wrong track"),(mask[:,0],"G0 · true"),(projected[:,0],"G0 · inferred")]):
        if title.startswith("G0"):
            panel(ax,g,data,title,ListedColormap([GREY,COLORS[0]]),(0,1))
        else:
            im = panel(ax,g,data,title,"magma",(0,3))
    fig.colorbar(im, ax=axes[1], label="Errors per site (first two)", shrink=.7)
    for ax, k, inferred in zip(axes[2],[9,9,13,13],[False,True]*2):
        panel(ax,g,(projected if inferred else mask)[:,k],f"G{k} · "+("inferred" if inferred else "true"),
              ListedColormap([GREY,COLORS[k]]),(0,1))
    emit(fig,out,"masks")


def failures(h, out):
    g, obs, cat, length, centers, identity, aligned, projected, hit = example(h,1,3)
    edges = cat["edges"]
    a, b = edges["left"][:], edges["right"][:]
    accepted = edges["status"][:] == 1
    fig, axes = plt.subplots(2,3, figsize=(13,8), layout="constrained")
    fig.suptitle("Native 1 × 1 at 3σ   |   G0 and G9   |   one accepted link per row", fontsize=15)
    u, v = g["U"][:], g["V"][:]
    grid = obs.grid
    extent = [grid[1,0,0]-.05,grid[1,0,-1]+.05, grid[0,0,0]-.05,grid[0,-1,0]+.05]
    for row, axis in enumerate(("U","v")):
        use = accepted & (identity[a] == 9) & (identity[b] == (0 if row else 9))
        use &= (obs.ray[b]-obs.ray[a] == (1 if row == 0 else len(u)))
        ids = np.flatnonzero(use)
        link = ids[np.argmin(abs(edges["distance"][:][ids]-.075))]
        peaks = [a[link],b[link]]
        names = ["Correct U link","Incorrect v link"]
        rays = obs.ray[peaks]
        px, py = u[rays%len(u)],v[rays//len(u)]
        y = np.zeros(len(length))
        for k in [9,0]:
            use = identity == k
            y[obs.ray[use]] = 1 if k == 0 else 2
        panel(axes[row,0], g, y, names[row], ListedColormap([GREY,COLORS[0],COLORS[9]]),(0,2))
        axes[row,0].plot(px,py,"ko-",markerfacecolor="white",lw=2)
        axes[row,0].set(xlim=(px[0]-4,px[0]+4), ylim=(py[0]-4,py[0]+4))
        data = g["empirical/signed_counts"][rays].reshape(2,*grid.shape[1:])
        for j, peak in enumerate(peaks):
            ax = axes[row,j+1]
            im = ax.imshow(data[j],origin="lower",extent=extent,cmap="inferno",interpolation="nearest",
                           vmin=0,vmax=max(1,data[:,15:26,17:31].max()))
            for k in (0,9):
                ax.scatter(*centers[k,::-1],marker="+",s=135,c=COLORS[k],linewidths=2)
            ax.scatter(*obs.angle[peak,::-1],facecolors="none",edgecolors="white",s=125)
            ax.set(xlim=(12.15,13.45),ylim=(3,4),xlabel="µ (°)",ylabel="φ (°)",
                   title=f"Site {rays[j]} · G{identity[peak]} · peak {peak}")
        fig.colorbar(im,ax=axes[row,1:],label="Counts (clipped below 0)",shrink=.72)
    fig.supxlabel("Blue + G0   /   orange + G9   /   white ring observed center   /   left maps show nearest matched identity")
    emit(fig,out,"links")

    fig, axes = plt.subplots(1,3, figsize=(11,5),layout="constrained")
    group = cat["group"][:]
    lab = np.zeros(len(length))
    sel = identity == 0
    lab[obs.ray[sel]] = 1
    lab[obs.ray[sel & (aligned == 9)]] = 2
    lab[obs.ray[sel & (aligned == 0)]] = 3
    panel(axes[0],g,length[:,0]>TOL,"G0 true support",ListedColormap([GREY,COLORS[0]]),(0,1))
    panel(axes[1],g,lab,"Where detected G0 went",
          ListedColormap([GREY,"#713c91",COLORS[9],COLORS[0]]),(0,3))
    sizes = np.bincount(group[sel])
    ids = np.flatnonzero(sizes)
    axes[2].bar(np.arange(len(ids))+1,np.sort(sizes[ids])[::-1],color="#713c91")
    axes[2].set(yscale="log",xlabel="Track rank",ylabel="Matched G0 sites",title=f"G0 spread over {len(ids)} tracks")
    fig.legend(handles=[Patch(color=c,label=t) for c,t in [(COLORS[0],"G0"),(COLORS[9],"Joined G9"),
                         ("#713c91","Other fragments")]],loc="outside lower center",ncol=3)
    emit(fig,out,"fragments")

def intensity(h, sums, out):
    g, obs, cat, length, _, identity, aligned, projected, hit = example(h,4,6)
    fig, axes = plt.subplots(2,3,figsize=(12,8),layout="constrained")
    scale = h.attrs["calibration_counts_per_um"]
    fig.suptitle("Staggered 4 × 4 at 6σ   |   projected G9   |   intensity and path error",fontsize=15)
    sel = aligned == 9
    r = obs.ray[sel]
    arrays = [obs.integral, g["empirical/integrals/integral_6discovery_lower"][:],
              sums["tiltAlt/4x/empirical/signed"][:]]
    for col, (method, value) in enumerate(zip(["6/6","6/3 unique","Signed"],arrays)):
        pred = np.zeros(len(length))
        pred[r] = value[sel]
        a = panel(axes[0,col],g,pred,method,"viridis",(0,1600))
        b = panel(axes[1,col],g,pred/scale-length[:,9],"Estimated − true","RdBu_r",(-10,10))
    fig.colorbar(a,ax=axes[0],label="Counts",extend="max",shrink=.75)
    fig.colorbar(b,ax=axes[1],label="Path error (µm)",extend="both",shrink=.75)
    emit(fig,out,"intensity")


def directions(out):
    with local(out/"links.csv").open() as f:
        records = [r for r in csv.DictReader(f) if r["rule"]=="base" and r["case"]=="tiltAlt"
                   and r["noise"]=="empirical"]
    fig, axes = plt.subplots(1,3,figsize=(12,4),layout="constrained")
    for ax, metric, name in zip(axes,["precision","recall","total_recall"],
                                ["Precision","Recall · detected pairs","Recall · all true pairs"]):
        for i, axis in enumerate(("U","v")):
            rows = sorted([r for r in records if r["axis"]==axis],key=lambda x:(x["bin"],x["cut"]),reverse=True)
            ax.bar(np.arange(4)+.35*(i-.5),[float(r[metric])*100 for r in rows],width=.35,label=axis)
        ax.set_xticks(range(4),[r["bin"]+"× / "+r["cut"]+"σ" for r in rows],rotation=20)
        ax.set(title=name,ylabel="Percent",ylim=(0,105))
    axes[0].legend()
    emit(fig,out,"directions")


if __name__ == "__main__":
    audit, out = [local(RUNS/name) for name in sys.argv[1:]]
    with h5py.File(local(BASE/"study.h5")) as h, h5py.File(local(audit/"audit.h5")) as sums:
        masks(h,out)
        failures(h,out)
        intensity(h,sums,out)
    directions(out)
