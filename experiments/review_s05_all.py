"""Independent readback and four review views of an S05 all-sheet reconstruction."""
from pathlib import Path
import argparse
import sys
import h5py
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from PIL import Image

sys.path.insert(0,str(Path(__file__).resolve().parent))
from s05_sudoku import RESULTS,COORDS,local,read,project_sheet,save,digest,identity
from dfxmproj2layer.registered_volume import colorize

DARK="#112b41"
TEAL="#007b72"
RUST="#bf541f"
PALE="#e5edf2"
mpl.rcParams.update({"font.size":11,"text.color":DARK,"axes.labelcolor":DARK,"axes.titleweight":"bold",
                     "axes.titlecolor":DARK,"axes.spines.top":False,"axes.spines.right":False})


def check(f,m):
    g,p,l = f["volume"],f["peaks"],f["layers"]
    owner = g["owner"][:].reshape(-1,101)
    r,d = np.nonzero(owner>=0)
    np.testing.assert_array_equal(p["ray"][:][owner[r,d]],r)
    angle = g["angles_deg"][:].reshape(-1,101,2)
    np.testing.assert_array_equal(angle[r,d],p["angle_deg"][:][owner[r,d]])
    assert np.isnan(angle[owner<0]).all()
    c = f["pct/cell"][:]
    native = f["pct/owner"][:]
    xyz = np.unravel_index(f["pct/voxel"][:],f["pct"].attrs["full_shape"])
    idx = tuple(v-start for v,start in zip(xyz,f["pct"].attrs["native_origin_yxz"]))
    np.testing.assert_array_equal(native[idx],owner.ravel()[c])
    inside = l["inside"][:].astype(bool)
    diff = angle[l["ray"][:],l["depth"][:]]-l["angle"][:]
    error = np.hypot(*diff.T)
    good = (error<=.10)&inside
    possible = l["local_matches"][:].any(1)
    assert np.all(~good|possible)
    metrics = m["scores"][-1]
    assert good.sum()==metrics["hits"] and len(r)==metrics["fill"]
    np.testing.assert_array_equal(np.bincount(owner[r,d],minlength=len(p["ray"])),p["assigned_bins"][:])
    peak = p["ray"][:]
    # Reconstruct the detector catalog from assigned path lengths on each ray.
    count,expected = p["assigned_bins"][:],p["area_bins"][:]
    area = p["area"][:]
    width = g["envelope"][:].reshape(-1,101).sum(1)
    total = np.bincount(peak,area,minlength=len(width))
    pred = count/width[peak]*total[peak]
    np.testing.assert_allclose(area,expected/width[peak]*total[peak],rtol=1e-10)
    bound = (pred-area).clip(0).sum()
    lost = (area-pred).clip(0).sum()
    np.testing.assert_allclose(lost-bound,area.sum()-pred.sum(),atol=.0001)
    # Maximum possible hits with one arbitrary peak per bin, no length or continuity rule.
    code = (l["ray"][:]*101+l["depth"][:])[inside]
    _,inverse = np.unique(code,return_inverse=True)
    matches = l["local_matches"][:][inside]
    pool = np.zeros((inverse.max()+1,matches.shape[1]),int)
    np.add.at(pool,inverse,matches)
    ceiling = pool.max(1).sum()
    assert good.sum()<=ceiling<=possible.sum()
    multi = np.bincount(inverse)>1
    residual = {}
    for label in f["controls"]:
        q = f["controls"][label][:]
        hist = np.bincount(q[q>=0],minlength=len(area))
        residual[label] = abs(area-hist/width[peak]*total[peak]).sum()/area.sum()
    residual["refined"] = (lost+bound)/area.sum()
    bins = f["orders/adjusted_edges_bins"][:]
    lengths = np.diff(f["orders/offset"][:])
    order_ray = np.repeat(np.arange(len(width)),lengths)
    n = np.bincount(peak,minlength=len(width))[order_ray]
    assert n.sum()==len(f["orders/permutation"])
    sizes = n[f["orders/adjusted_id"][:]]+1
    assert sizes.sum()==len(bins)
    for row in np.split(bins,np.cumsum(sizes)[:-1]):
        assert np.all(np.diff(row)>0)
    state = np.full(len(good),-1)
    state[inside&~possible] = 0
    state[inside&possible&~np.isfinite(error)] = 1
    state[inside&possible&np.isfinite(error)] = 2
    state[good] = 3
    return dict(inside_counts=np.bincount(state[inside]),multi_observation_bins=int(multi.sum()),
                single_label_ceiling=ceiling,integral_residual=residual,
                deficit_fraction=lost/area.sum(),excess_fraction=bound/area.sum(),
                projection_fraction_represented=area[count>0].sum()/area.sum(),
                assigned_with_sheet=int(((owner>=0)&(g["layer_count"][:].reshape(owner.shape)>0)).sum()),
                outside=int((~inside).sum())),state,pred


def mosaic(f,angles,valid,mask):
    grid = f["display/motors_deg"][:].reshape(2,-1)
    phi,mu = np.linspace(grid.min(1),grid.max(1),256).T
    c = colorize(*np.moveaxis(angles,-1,0),valid,f["display/key"][:],phi,mu)
    c[mask&~valid] = [195,207,217]
    c[~mask] = [245,248,250]
    return c


def header(title,sub):
    fig = plt.figure(figsize=(15,9))
    fig.text(.04,.935,title,size=22,weight="bold")
    fig.text(.04,.891,sub,size=12)
    fig.text(.04,.969,"S05     /     4C.5      •      TF57 REDO 8.1      •      ALL INTERSECTING SHEETS SUPPLIED",
             size=10,color=TEAL,weight="bold")
    return fig


def color_key(fig,f,position):
    ax = fig.add_axes(position)
    ax.imshow(f["display/key"][:],origin="lower",extent=[10.45,14.35,1.5,5.5],aspect="auto")
    ax.set(xlabel="μ (°)",ylabel="φ (°)",xticks=[10.45,12.4,14.35],yticks=[1.5,3.5,5.5])
    ax.tick_params(labelsize=9)


def volume(f,m):
    fig = header("A 3D angular reconstruction of the S05 strip",
                 "Native PCT coordinates   /   0.65 µm voxel pitch   /   Outer sample envelope   /   Two measured motor coordinates per assigned voxel")
    labels = f["pct/owner"][:]
    origin = f["pct"].attrs["native_origin_yxz"]
    centers = f["peaks/angle_deg"][:]
    palette = mosaic(f,centers,np.ones(len(centers),bool),np.ones(len(centers),bool))
    y,x,z = np.nonzero(labels>=0)
    subsample = np.arange(0,len(x),31)
    j = labels[y[subsample],x[subsample],z[subsample]]
    ax = fig.add_axes([-.025,.065,.68,.795],projection="3d",proj_type="ortho")
    X,Y,Z = [(a[subsample]+o)*.65 for a,o in zip((x,y,z),origin[[1,0,2]])]
    ax.scatter(X,Y,Z,c=palette[j]/255,s=5,depthshade=False,lw=0)
    ax.set_box_aspect([np.ptp(X),np.ptp(Y),np.ptp(Z)],zoom=1.03)
    ax.view_init(26,-54)
    ax.set(xlabel="PCT X (µm)",ylabel="PCT Y (µm)",zlabel="PCT Z (µm)")
    for axis in [ax.xaxis,ax.yaxis,ax.zaxis]:
        axis.set_pane_color((.95,.97,.98,1))
    color_key(fig,f,[.71,.585,.15,.243])
    a = m["scores"][-1]
    fig.text(.661,.445,"Darfix HSV    /    φ vertical, μ horizontal",weight="bold",size=12)
    fig.text(.661,.376,f"{m['pct']['assigned']:,} assigned native voxels",weight="bold",size=16,color=TEAL)
    fig.text(.661,.325,f"{a['fill']:,} / {a['envelope']:,} ray bins filled  ({a['fill']/a['envelope']:.1%})",size=13)
    fig.text(.661,.269,"Unresolved locations are omitted.\nSimilar colors can belong to separate grains.\nInternal phase gaps can be bridged by this model.",va="top",linespacing=1.6)
    fig.text(.04,.042,"Points sample every 31st assigned voxel. The complete reconstruction is in volume.h5. The PCT grid oversamples the independent angular measurements.",color=DARK)
    return fig


def inclined(f,m):
    fig = header("Where the layers intersect three inclined sections",
                 "Each row is a separate inclined plane. Left shows the projection-only solution. Right shows the reconstruction fitted to all available sheets.")
    env = f["volume/envelope"][:]
    peaks = f["peaks/angle_deg"][:]
    l = f["layers"]
    r,d = l["ray"][:],l["depth"][:]
    err = l["error_deg"][:]
    for j,row in enumerate((94,100,106)):
        for i,name in enumerate(("controls/projection","volume/owner")):
            o = f[name][:].reshape(env.shape)[row-88]
            rgb = mosaic(f,peaks[o],o>=0,env[row-88])
            ax = fig.add_axes([.063+.389*i,.623-.258*j,.359,.222])
            ax.imshow(rgb.transpose(1,0,2),origin="lower",extent=(1.5,253.5,-.5,100.5),
                      aspect="auto",interpolation="nearest")
            ax.set(xlim=(74,174),ylim=(10,78))
            if not i: ax.set_ylabel(f"Row {row}\nDepth bin")
            if j==2: ax.set_xlabel("Projection column")
            if i:
                select = (r//252==row-88)&l["inside"][:].astype(bool)
                for hit,col in [(True,"#103c3c"),(False,"#bb430f")]:
                    use = select & (err<=.1 if hit else (err>.1)&np.isfinite(err))
                    ax.scatter(r[use]%252+2,d[use],s=5,c=col,edgecolors="white",lw=.23)
                if row==100:
                    ax.axvline(125,ls="--",c=DARK,lw=1)
    color_key(fig,f,[.861,.632,.108,.181])
    fig.text(.832,.496,"●  Matched",weight="bold",color="#103c3c")
    fig.text(.832,.451,"●  Disagreed",weight="bold",color="#bb430f")
    fig.text(.832,.391,"Dots mark supplied\nobservations with a\nprediction. Several\ncan coincide.",va="top",linespacing=1.5)
    fig.text(.832,.239,"Gray is unresolved.\nThe dashed line\nmarks P05.",va="top",linespacing=1.5)
    fig.text(.04,.028,"Each depth bin spans 2.655 µm along the registered path. One column spans 1.839 µm nominally. The two axes are scaled independently.")
    return fig


def sections(f,m):
    fig = header("Horizontal sections at three supplied layer heights",
                 "Same registered sites in each column   /   Only sites in the strip envelope are shown   /   Gray marks missing or unresolved angles")
    l = f["layers"]
    peaks = f["peaks/angle_deg"][:]
    measured = l["site"][:]
    info = read(COORDS)
    env = f["volume/envelope"][:].reshape(-1,101)
    o = f["volume/owner"][:].reshape(env.shape)
    gray = f["volume/pct_mean"][:].reshape(env.shape)
    y,x = np.mgrid[141:176,56:162]
    for j,k in enumerate((27,30,33)):
        sites = np.stack((x,y,np.full_like(x,k)),axis=-1).reshape(-1,3)
        _,r,d,keep = project_sheet(sites,info)
        r = r.clip(0,len(env)-1)
        use = keep & env[r,d]
        label = o[r,d]
        assigned = mosaic(f,peaks[label],(label>=0)&use,use)
        candidates = np.full((len(d),2),np.nan)
        pick = np.flatnonzero((measured[:,2]==k)&l["inside"][:].astype(bool))
        pick = pick[l["area"][:][pick].argsort(kind="stable")]
        # Display the largest assigned layer integral only. Score every peak.
        for a in pick:
            col,row,_ = measured[a]
            candidates[(row-141)*106+col-56] = l["angle"][a]
        obs = mosaic(f,candidates,np.isfinite(candidates[:,0]),use)
        for i,image in enumerate((np.where(use,gray[r,d],np.nan).reshape(y.shape),
                                  obs.reshape(*x.shape,3),assigned.reshape(*x.shape,3))):
            ax = fig.add_axes([.063+.315*i,.626-.252*j,.287,.197])
            ax.imshow(image,cmap="gray",vmin=15,vmax=55,extent=(55.5,161.5,175.5,140.5),
                      interpolation="nearest",aspect="auto")
            if i==0: ax.set_ylabel(f"Layer {k}\nLayer row")
            if j==0: ax.set_title(("Registered PCT mean","Measured layer peak","Reconstructed projection peak")[i])
            if j==2: ax.set_xlabel("Layer column")
    fig.text(.04,.036,"PCT shows mean contrast in the nearest registered ray bin. The middle column shows the largest eligible integral at each site. All peaks enter the scores.")
    return fig


def residuals(f,m,state,pred):
    fig = header("What the reconstruction still fails to explain",
                 "All 18 measured sheets are inputs. Agreement uses a 0.10° radius in (φ, μ). These are consistency checks on the fitted data.")
    l,p = f["layers"],f["peaks"]
    sheet = l["site"][:,2]
    k = np.arange(22,40)
    ax = fig.add_axes([.085,.51,.51,.31])
    bottom = np.zeros(len(k))
    for i,col,name in [(3,TEAL,"Agreement"),(2,RUST,"Compatible peak, different assignment"),
                       (1,"#f4b448","Compatible peak, unresolved"),(0,"#8da1b5","No eligible angular match")]:
        values = np.array([np.sum((state==i)&(sheet==j)) for j in k])
        ax.bar(k,values,bottom=bottom,color=col,label=name)
        bottom += values
    ax.set(xlabel="Layer index",ylabel="Observations",xticks=k)
    ax.legend(loc="upper left",bbox_to_anchor=(1.06,1),frameon=False,labelspacing=1.0)
    a = m["scores"][-1]
    fig.text(.642,.587,f"{a['hits']:,} / {a['total']:,} observations matched",weight="bold",size=15)
    fig.text(.642,.54,f"{a['compatible']:,} have any compatible peak at the registered pixel.")
    ray = p["ray"][:]
    area = p["area"][:]
    total = np.bincount(ray,area,minlength=6300)
    assigned = f["volume/owner"][:].reshape(-1,101)
    env = f["volume/envelope"][:].reshape(-1,101)
    unmatched = np.bincount(l["ray"][:][state==0],minlength=6300)
    items = [(((assigned<0)&env).sum(1)/env.sum(1).clip(1),"Unresolved fraction",1),
             (unmatched,"Unmatched layer peaks",int(unmatched.max())),
             (np.bincount(ray,abs(area-pred),minlength=6300)/total.clip(1),"Relative integral residual",None)]
    for j,(data,title,high) in enumerate(items):
        ax = fig.add_axes([.06+j*.318,.164,.247,.182])
        a = np.where(env.any(1) if j!=2 else total>0,data,np.nan).reshape(25,252)
        im = ax.imshow(a,cmap="magma",vmin=0,vmax=high,extent=(1.5,253.5,112.5,87.5),aspect="auto",interpolation="nearest")
        ax.set(xlim=(74,174),xlabel="Projection column",title=title)
        if j==0: ax.set_ylabel("Projection row")
        fig.colorbar(im,ax=ax,fraction=.045,pad=.02)
    fig.text(.04,.046,"Right map sums absolute differences between measured and back-projected peak integrals, divided by total eligible intensity. Unresolved bins contribute no signal.")
    fig.text(.04,.019,"The forward check assumes equal scattering per unit length on each ray. This is a peak-integral comparison and omits the instrument response.")
    return fig


def review(folder,out):
    m = read(local(folder/"summary.json"))
    assert m["parents"]["coordinates"]==digest(COORDS)
    for name,value in m["outputs"].items():
        assert digest(local(folder/name))==value
    out.mkdir(exist_ok=False)
    with h5py.File(folder/"volume.h5") as f:
        stats,state,pred = check(f,m)
        print(stats,flush=True)
        for fn in (volume,inclined,sections,residuals):
            fig = fn(f,m,state,pred) if fn is residuals else fn(f,m)
            path = out/(fn.__name__+".png")
            fig.savefig(path,dpi=160)
            plt.close(fig)
            with Image.open(path) as im:
                assert im.size==(2400,1440)
                im.verify()
    save(out/"review.json",dict(**identity(),stats=stats,source=digest(folder/"summary.json"),
                                 script=digest(Path(__file__).resolve()),
                                 figures={p.name:digest(p) for p in out.glob("*.png")}))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run")
    parser.add_argument("review")
    args = parser.parse_args()
    folder = local(RESULTS/args.run)
    out = local(folder/args.review)
    if folder.parent!=RESULTS or out.parent!=folder:
        raise ValueError("Expected a run and a fresh review subdirectory")
    review(folder,out)
