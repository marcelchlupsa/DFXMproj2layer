"""Two conditional, object-space sensitivity figures for one TF57 projection bin."""
import argparse
import csv
import json
from pathlib import Path
import platform
import sys

import h5py
import scipy
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle
from PIL import Image
from scipy.spatial.transform import Rotation

sys.path.insert(0,str(Path(__file__).resolve().parent))
from render_tf57_strain import load_sweep
from s05_sudoku import ROOT, RESULTS, RAYS, local, digest, checked

X, Y = 125, 100
RAY = (Y-88)*252+X-2
NAVY, BLUE, TEAL, RUST, INK = "#10293f", "#295f9f", "#00796f", "#bb4a16", "#19384c"
PALE, MUTED = "#e9f0f5", "#496476"
mpl.rcParams.update({"font.family":"DejaVu Sans","font.size":11,"axes.spines.top":False,
                     "axes.spines.right":False,"axes.edgecolor":"#a0b3c0","text.color":INK,
                     "axes.labelcolor":INK,"xtick.color":MUTED,"ytick.color":MUTED})


def inputs():
    archive = local(RESULTS/"strain_gradient/tf57-strain-v2/summary.json")
    m = json.loads(archive.read_text())
    files = [local(ROOT/"data/legacy-stage-0b4"/s) for s in
             ("tf57/TF57_DARLING.h5","tf57/TF57_profile.csv","tf57_match/inventory.csv")]
    hashes = {}
    for path in files:
        key = path.relative_to(ROOT).as_posix()
        hashes[key] = digest(path)
        if hashes[key] != m["sha256"][key]:
            raise ValueError(f"Unexpected TF57 source {key}")
    _,_,maps,_,info = load_sweep(files)
    for k in ("pitch_um","anchor_saved_row","predicted_ue_per_saved_px","two_theta_deg","bin_count"):
        np.testing.assert_allclose(info[k],m[k],atol=1e-9,rtol=0)
    with files[2].open(encoding="utf8") as f:
        g = next(csv.DictReader(f))
    bank = local(RESULTS/"s05-lines-v2/baseline.h5")
    sha,meta = checked(bank)
    if digest(local(RAYS)) != meta["parents"]["rays"]:
        raise ValueError("S05 ray archive changed")
    ref_file = local(bank.with_name("reference.h5"))
    if digest(ref_file) != meta["outputs"]["reference.h5"]:
        raise ValueError("Layer reference changed")
    for path in (archive,bank,ref_file,bank.with_suffix(".json"),RAYS,Path(__file__).resolve(),
                 ROOT/"experiments/render_tf57_strain.py",ROOT/"src/dfxmproj2layer/strain.py",
                 ROOT/"src/dfxmproj2layer/scan.py"):
        hashes[path.relative_to(ROOT).as_posix()] = digest(local(path))
    with h5py.File(bank) as b,h5py.File(RAYS) as r:
        ix = b["ray"][:]==RAY
        p = r["projection"]
        idx = b["eligible_index"][:][ix]
        assert p["pixel"][RAY] == Y*256+X and len(idx)==9
        ranks,angles = p["local_rank"][:][idx],b["angle"][:][ix]
        np.testing.assert_allclose(angles,p["angle_deg"][:][idx],rtol=0,atol=1e-7)
        grid = p["motors_deg"][:].reshape(2,-1).T
        assert grid.shape==(1640,2) and np.isfinite(grid).all()
        np.testing.assert_allclose(grid[0],[float(g["phi_start"]),float(g["mu_start"])],atol=.001)
        bins = np.flatnonzero(b["envelope"][RAY])
        assert len(bins)==54 and np.all(np.diff(bins)==1)
        step = float(b.attrs["pitch_um"])
    matches = []
    with h5py.File(ref_file) as f:
        layers = f["site"][:,2]
        for i in np.flatnonzero((f["ray"][:]==RAY)&f["inside"][:].astype(bool)&(layers%2==1)):
            d = np.linalg.norm(angles-f["angle"][i],axis=1)
            for j in np.flatnonzero(d<=.10):
                matches.append(dict(layer=int(layers[i]),depth=int(f["depth"][i]),
                                    rank=int(ranks[j]),gap_deg=float(d[j])))
    return maps[1:],grid,angles,dict(
        pixel_xy=[X,Y],ray=RAY,local_ranks=ranks.tolist(),step_um=step,bins=bins.tolist(),
        half_path_um=len(bins)*step/2,scan=info,omega=float(g["omega"]),chi=float(g["chi"]),
        sha256=hashes,python=platform.python_version(),numpy=np.__version__,h5py=h5py.__version__,
        matplotlib=mpl.__version__,scipy=scipy.__version__,odd_matches=matches)


def bragg(beta,ue):
    theta = np.deg2rad(beta)/2
    return 2*(np.arcsin(np.sin(theta)/(1+np.asarray(ue)*1e-6))-theta)


def stage(angles,m):
    phi,mu = np.atleast_2d(angles).T
    outer = Rotation.from_euler("YZX",np.column_stack((-mu,np.full_like(phi,m["omega"]),
                                  np.full_like(phi,m["chi"]))),degrees=True)
    return (outer*Rotation.from_euler("y",-phi[:,None],degrees=True)).as_matrix()


def projected(a,ref,m,pivot=(0.,0.,0.),corner=(0.,0.)):
    """Inverse rigid motion. Coordinates are (transverse, normal, axial) in the reference view."""
    beta = np.deg2rad(m["scan"]["two_theta_deg"])
    c,s = np.cos(beta),np.sin(beta)
    basis = np.array([[0,-s,c],[1,0,0],[0,c,s]])
    q = basis.T@stage(ref,m)[0]@stage(a,m).transpose(0,2,1)@basis
    p = np.asarray(pivot)
    origin = p+q@(np.r_[corner,0.]-p)
    slope = q[:,:2,2]/q[:,2,2,None]
    offset = origin[:,:2]-slope*origin[:,2,None]
    return offset,slope


def analyze(maps,grid,angles,m):
    beta = m["scan"]["two_theta_deg"]
    h = m["half_path_um"]
    pitch = m["scan"]["pitch_um"]*4
    for name,im in zip(("empirical","aperture"),maps):
        a = im[88:113,2:254]
        finite = a[np.isfinite(a)]
        scale = np.percentile(abs(finite),95)
        d = bragg(beta,scale)
        # Independent check against Bragg's law and linearized sensitivity.
        theta = np.deg2rad(beta)/2
        np.testing.assert_allclose((1+finite*1e-6)*np.sin(theta+bragg(beta,finite)/2),
                                   np.sin(theta),atol=1e-15,rtol=0)
        np.testing.assert_allclose(d,-2*np.tan(theta)*scale*1e-6,rtol=.001,atol=0)
        m[name] = dict(n=len(finite),p05_ue=im[Y,X],p05_delta_deg=np.rad2deg(bragg(beta,im[Y,X])),
                       p05_edge_nm=abs(h*np.tan(bragg(beta,im[Y,X])))*1000,
                       abs_ue_p50_95_99_max=np.percentile(abs(finite),[50,95,99,100]).tolist(),
                       p95_scale_delta_deg=np.rad2deg(d),p95_scale_edge_nm=1000*h*abs(np.tan(d)),
                       p95_fraction_bin=h*abs(np.tan(d))/pitch,
                       p95_pupil_um=abs(np.tan(d))*m["scan"]["L_mm"]*1000)
    ref = (grid.max(0)+grid.min(0))/2
    m.update(motor_min=grid.min(0).tolist(),motor_max=grid.max(0).tolist(),reference=ref.tolist(),
             peaks_deg=angles.tolist(),pitch_um=pitch)
    # Exact mu-only slope, and phi sensitivity to the included axis angle.
    np.testing.assert_allclose(projected(ref,ref,m)[1],0,atol=1e-14)
    mu_slope = projected(ref+[0.,1.],ref,m)[1][0]
    np.testing.assert_allclose(mu_slope,[0,-np.tan(np.deg2rad(1))],atol=1e-14)
    np.testing.assert_allclose(abs(projected(ref+[.001,0],ref,m)[1][0,0])/np.deg2rad(.001),
                               abs(np.sin(np.deg2rad(beta-ref[1]))),atol=1e-6)
    shifted = (0.,-50.,0.)
    for key,a in (("full",grid),("phi",np.column_stack((grid[:,0],np.full(len(grid),ref[1])))),
                  ("mu",np.column_stack((np.full(len(grid),ref[0]),grid[:,1]))),("peaks",angles)):
        off,sl = projected(a,ref,m)
        end = off+h*sl
        x0,x1 = projected(a,ref,m,shifted)
        other = np.vstack([x0+h*x1,x0-h*x1])
        m[key] = dict(max_abs_uv_um=abs(end).max(0).tolist(),max_radial_um=np.linalg.norm(end,axis=1).max(),
                      max_tilt_deg=np.rad2deg(np.arctan(np.linalg.norm(sl,axis=1))).max(),
                      off_axis_50um_max_uv=abs(other).max(0).tolist())
        if key=="peaks":
            m[key].update(uv_um=end.tolist(),outside_center=int((abs(end).max(1)>pitch/2).sum()))
            for match in m["odd_matches"]:
                j = m["local_ranks"].index(match["rank"])
                s = (match["depth"]-np.mean(m["bins"]))*m["step_um"]
                match.update(s_um=s,shift_um=float(np.linalg.norm(off[j]+s*sl[j])))
    # Confirm the finite-pixel test before drawing the highlighted rays.
    uv = np.asarray(m["peaks"]["uv_um"])
    assert np.array_equal(np.asarray(m["local_ranks"])[abs(uv).max(1)>pitch/2],[7,12])
    return ref


def canvas(number,title,sub):
    fig = plt.figure(figsize=(16,10),facecolor="white")
    fig.add_artist(Rectangle((0,.875),1,.125,transform=fig.transFigure,fc=NAVY,zorder=-1))
    fig.text(.035,.959,"TF57    /    SCAN 8.1      +      S05    /    P05                                      GAUGE VOLUME    "+number+"   OF   02",
             fontsize=11,weight="bold",color="#89e1cf")
    fig.text(.035,.914,title,size=23,weight="bold",color="white")
    fig.text(.035,.889,sub,size=12,color="#e0edf5")
    return fig


def label(fig,x,y,txt):
    fig.text(x,y,txt,weight="bold",size=15,color=NAVY)


def panel(fig,area,color="#edf4f7"):
    fig.add_artist(Rectangle(area[:2],area[2],area[3],transform=fig.transFigure,fc=color,zorder=-1))


def strain_fig(maps,m):
    h,p,beta = m["half_path_um"],m["pitch_um"],m["scan"]["two_theta_deg"]
    fit,ap = m["empirical"],m["aperture"]
    a,b = [k["abs_ue_p50_95_99_max"][1] for k in (fit,ap)]
    fig = canvas("01","How far can elastic strain shift a projection ray?",
        f"Fixed wavelength   /   Nominal 2θ = {beta:.5f}°   /   Pixel (125, 100)   /   {p:.3f} µm wide after 4 × 4 binning   /   {2*h:.1f} µm registered path")
    label(fig,.035,.824,"A    Residual strain after gradient removal")
    # Same crop, orientation, masks and color scale for both corrections.
    for j,(im,name,color) in enumerate(zip(maps,("Fitted slope","Aperture slope"),(TEAL,BLUE))):
        ax = fig.add_axes([.053,.66-.139*j,.279,.098])
        show = ax.imshow(im[88:113,90:161],extent=(89.5,160.5,112.5,87.5),
                         aspect="equal",cmap="RdBu_r",vmin=-650,vmax=650,interpolation="nearest")
        ax.set_facecolor(PALE)
        ax.scatter(X,Y,s=96,facecolors="none",edgecolors=NAVY,lw=1.6)
        ax.set_yticks([88,100,112])
        ax.set_xticks([90,105,125,145,160] if j else [])
        ax.tick_params(labelsize=9)
        ax.set_ylabel("Row",size=10,labelpad=1)
        if j: ax.set_xlabel("Detector column",size=10,labelpad=2)
        fig.text(.05,.779-.139*j,name+"    /    P05  "+f"{im[Y,X]:+.1f} µε",size=12,weight="bold",color=color)
    bar = fig.add_axes([.312,.525,.009,.228])
    fig.colorbar(show,cax=bar,ticks=[-650,0,650],extend="both").set_label("Residual (µε)",size=10)
    label(fig,.423,.824,"B    Bragg shift at fixed wavelength")
    fig.text(.423,.78,r"$\Delta(2\theta) = 2\arcsin[\sin\theta_0/(1+\varepsilon)]-2\theta_0"
                           r"\;\approx\;-2\tan\theta_0\,\varepsilon$   (radians)",size=14)
    ax = fig.add_axes([.49,.535,.458,.205])
    e = np.linspace(-1400,1400,401)
    ax.axhline(0,color="#a6b6c1",lw=1)
    ax.axvspan(-a,a,fc="#dbf1ec")
    ax.plot(e,1e3*np.rad2deg(bragg(beta,e)),color=NAVY,lw=2.4)
    ax.scatter([a,-a],1e3*np.rad2deg(bragg(beta,np.array([a,-a]))),s=48,c=TEAL,zorder=5)
    ax.text(565,18,"95th percentile of |residual|",color=TEAL,weight="bold",size=10)
    ax.text(565,6,f"Fitted     {a:.0f} µε\nAperture  {b:.0f} µε",size=11,color=TEAL)
    ax.text(-1320,-21,"Tension lowers 2θ",size=11,color=MUTED)
    ax.set(xlim=(-1400,1400),ylim=(-27,27),xlabel="Assumed elastic strain along the reflection (µε)",
           ylabel="Change in 2θ (mdeg)")
    ax.grid(axis="y",alpha=.2)
    fig.text(.425,.451,f"Shading uses all {fit['n']:,} valid S05 bins, rows 88–112. The maps at left show a crop.",color=MUTED,size=11)
    label(fig,.035,.392,"C    Close-up of one edge of the pixel")
    fig.text(.035,.361,"Distance from the nominal upper edge, vertically magnified",color=MUTED)
    ax = fig.add_axes([.089,.144,.391,.183])
    s = np.linspace(-h,h,201)
    ax.axhspan(-16,0,color=PALE)
    ax.axhline(0,color=NAVY,ls="--",lw=1.3)
    for eps,col in ((-a,RUST),(a,TEAL)):
        ax.plot(s,1000*s*np.tan(bragg(beta,eps)),lw=2.5,c=col,
                label=f"{eps:+.0f} µε")
    ax.set(xlim=(-h,h),ylim=(-16,16),yticks=[-12,0,12],
           xlabel="Along nominal ray from assumed focus (µm)",ylabel="Edge shift (nm)")
    ax.text(-68,12,"Outside nominal bin",weight="bold",size=10,color=MUTED)
    ax.text(-68,-14,"Inside nominal bin",weight="bold",size=10,color=MUTED)
    ax.legend(loc="upper center",bbox_to_anchor=(.61,1.04),ncol=2,frameon=False,fontsize=10,
              handlelength=1.3,columnspacing=.9)
    panel(fig,[.52,.095,.448,.31])
    fig.text(.54,.361,f"{fit['p95_scale_edge_nm']:.1f} nm at the end of the path",size=18,color=TEAL,weight="bold")
    fig.text(.54,.321,f"At +{a:.0f} µε,  Δ2θ = {fit['p95_scale_delta_deg']:.4f}°   ·   shift = |s tan(Δ2θ)|",size=12)
    fig.text(.54,.282,f"At |s| = {h:.1f} µm this is {100*fit['p95_fraction_bin']:.2f}% of a 4 × 4 bin.\nThe aperture correction gives {ap['p95_scale_edge_nm']:.1f} nm at its own 95th percentile.",
             linespacing=1.5,size=11.7,va="top")
    fig.text(.54,.201,f"At P05 itself the two residuals imply {fit['p05_edge_nm']:.1f} and {ap['p05_edge_nm']:.1f} nm.",size=11.7)
    fig.text(.54,.163,f"At the objective the same angular shift spans ~{fit['p95_pupil_um']:.0f} µm.\nThat affects transmission, a separate effect from sample parallax.",
             linespacing=1.5,va="top",color=MUTED,size=11.2)
    fig.text(.035,.042,"Only a thin strip outside the nominal pixel is added in this model. The maps are projected strain proxies from the ccmth sweep.",weight="bold",size=11.4)
    fig.text(.035,.016,"Ideal focus at midpath. Peak-specific strain, divergence, defocus and blur are uncalibrated. The percentile describes spatial variation, not a confidence limit.",color=MUTED,size=10.4)
    return fig


def motor_fig(grid,angles,ref,m):
    h,p = m["half_path_um"],m["pitch_um"]
    ids = np.array(m["local_ranks"])
    fig = canvas("02","Can a peak come from outside the nominal gauge volume?",
       f"Specimen coordinates relative to the scan midpoint   /   φ₀ = {ref[0]:.3f}°   /   μ₀ = {ref[1]:.3f}°   /   ω = −90°   /   Pixel (125, 100)   /   4 × 4 bin")
    label(fig,.035,.822,"A    Same detector pixel, different specimen paths")
    fig.text(.035,.785,"Side view through the path midpoint   /   Normal scale exaggerated",color=MUTED)
    ax = fig.add_axes([.085,.516,.436,.236])
    off,slope = projected(grid,ref,m)
    s = np.array([-h,h])
    ax.axhspan(-p/2,p/2,fc=PALE)
    for k in (slope[:,1].argmax(),slope[:,1].argmin()):
        ax.plot(s,off[k,1]+slope[k,1]*s,ls="--",color=BLUE,lw=1.8)
    off,sl = projected(angles,ref,m)
    for i,r in enumerate(ids):
        ax.plot(s,off[i,1]+sl[i,1]*s,color=RUST if r in (7,12) else TEAL,
                alpha=1 if r in (7,12) else .75,lw=2.1 if r in (7,12) else 1.3)
    ax.text(-68,2.64,"Full scan extrema",color=BLUE,weight="bold",size=10)
    ax.text(-68,-2.99,"Lines show ray centers",size=10,color=MUTED)
    ax.text(69,1.27,"#12",color=RUST,weight="bold",ha="right")
    ax.text(69,-1.62,"#7",color=RUST,weight="bold",ha="right")
    ax.set(xlim=(-h,h),ylim=(-3.15,3.15),xlabel="Along the reference ray (µm)",ylabel="Normal shift v (µm)")
    ax.set_yticks([-2,-p/2,0,p/2,2],["−2","−0.92","0","+0.92","+2"])
    label(fig,.035,.408,"B    Motor contributions at the path end")
    fig.text(.035,.375,"Each motor varied alone, then jointly. Pivot at path midpoint.",color=MUTED)
    for j,(name,deg,key) in enumerate([("φ only","±2.00°","phi"),("μ only","±1.95°","mu"),
                                   ("Full grid","1,640 settings","full"),("P05 peaks","9 centers","peaks")]):
        y = .31-j*.049
        val = m[key]["max_radial_um"]
        color = TEAL if j==3 else BLUE
        fig.text(.045,y,name,weight="bold")
        fig.text(.13,y,deg,color=MUTED)
        panel(fig,[.247,y-.001,val*.086,.014],color)
        fig.text(.253+val*.086,y,f"{val:.2f} µm",weight="bold",color=color)
    fig.text(.045,.107,"Bars give the largest center displacement relative to the reference.",size=10.7,color=MUTED)
    label(fig,.565,.822,"C    End view at +71.7 µm")
    fig.text(.565,.785,"The pivot position controls the lateral shift.",color=MUTED)
    # Restrict the overlay to a single peak footprint. All 1,640 rays are shown by their centers.
    for j,pivot in enumerate([(0.,0.,0.),(0.,-50.,0.)]):
        ax = fig.add_axes([.58+.203*j,.431,.169,.310])
        ax.add_patch(Rectangle((-p/2,-p/2),p,p,fc=PALE,ec=NAVY,lw=1.6))
        for a,fc,z,sz in ((grid,BLUE,2,2.6),(angles,TEAL,4,30)):
            off,sl = projected(a,ref,m,pivot)
            uv = off+h*sl
            ax.scatter(*uv.T,s=sz,c=fc,alpha=.55 if z==2 else 1,zorder=z,lw=0)
        pick = np.isin(ids,[7,12])
        ax.scatter(*uv[pick].T,c=RUST,s=36,zorder=6,edgecolors="white",lw=.7)
        outline = []
        for corner in np.array([[-1,-1],[1,-1],[1,1],[-1,1],[-1,-1]])*p/2:
            o,t = projected(angles[ids==12],ref,m,pivot,corner)
            outline.append((o+h*t)[0])
        ax.plot(*np.array(outline).T,c=RUST,lw=1.6,ls="--",zorder=5)
        ax.set(xlim=(-2.55,2.55),ylim=(-3,3),aspect="equal",xlabel="Transverse u (µm)",xticks=[-2,0,2])
        if not j: ax.set_ylabel("Normal v (µm)")
        ax.set_title(("Centered pivot","Pivot 50 µm below")[j],color=NAVY,weight="bold",size=11)
    fig.text(.566,.365,"■  Reference bin",weight="bold",color=NAVY)
    fig.text(.738,.365,"●  Scan centers",weight="bold",color=BLUE)
    fig.text(.566,.33,"●  P05 centers",color=TEAL,weight="bold")
    fig.text(.738,.33,"●  #7, #12    ╌  #12 bin",color=RUST,weight="bold")
    panel(fig,[.558,.091,.412,.207])
    fig.text(.575,.258,"Two of nine centers cross the nominal edge",weight="bold",size=14,color=RUST)
    fig.text(.575,.224,"With a centered pivot, #7 and #12 pass the ±0.92 µm edge\nnear the ends. Their actual scattering depths are unknown.\nWith a 50 µm offset, the largest lateral shift among peaks\nrises from 0.15 to 1.33 µm. Both pivots are illustrative.",
             va="top",linespacing=1.55,size=11.3)
    fig.text(.035,.048,"The motors rotate the specimen under a fixed laboratory ray. Their recorded positions make this a geometric correction once the pivot is calibrated.",weight="bold",size=11.2)
    fig.text(.035,.019,"ID03 axes from Isern et al. (2025), PDF p. 8. Nominal 2θ = 18.017°. Full scan bounds include settings without a peak. Detector blur and beam divergence are excluded.",color=MUTED,size=10.2)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",help="Fresh directory name inside results")
    name = parser.parse_args().output
    if Path(name).name!=name or name in ("",".",".."):
        raise ValueError("Choose a new folder name under results")
    folder = local(RESULTS/name)
    folder.mkdir(exist_ok=False)
    maps,grid,angles,m = inputs()
    ref = analyze(maps,grid,angles,m)
    m["outputs"] = {}
    for fname,fig in (("strain.png",strain_fig(maps,m)),("motors.png",motor_fig(grid,angles,ref,m))):
        path = folder/fname
        fig.savefig(path,dpi=180,facecolor="white")
        plt.close(fig)
        with Image.open(path) as im:
            assert im.size==(2880,1800)
            im.verify()
        m["outputs"][fname] = digest(path)
    (folder/"summary.json").write_text(json.dumps(m,indent=2,allow_nan=False),encoding="utf8")
    print(folder, m["outputs"])


if __name__=="__main__":
    main()
