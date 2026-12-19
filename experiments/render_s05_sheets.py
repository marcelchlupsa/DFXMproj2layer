"""Draw 3B.3 figures from the recorded geometry, sheet signals and projection."""
import argparse
from pathlib import Path
import hashlib
import json

import h5py
import numpy as np
from matplotlib.figure import Figure
from matplotlib.patches import Polygon, Patch
from matplotlib.colors import LinearSegmentedColormap
import matplotlib as mpl

ROOT = Path(__file__).resolve().parents[1]
INK, MUTED, GRID = "#112e46", "#486177", "#dce5ec"
A, B, TEAL, GOLD = "#2a64ac", "#c24235", "#00776c", "#ad6000"
V_COLORS = [TEAL, INK, GOLD]


def page(title, subtitle):
    mpl.rcParams.update({"font.size": 11, "text.color": INK, "axes.labelcolor": INK,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.edgecolor": "#8195a6", "xtick.color": MUTED,
                         "ytick.color": MUTED, "legend.frameon": False})
    fig = Figure(figsize=(15, 10.2), facecolor="white")
    fig.text(.064, .945, title, fontsize=22, weight="bold")
    fig.text(.064, .901, subtitle, fontsize=13, color=MUTED)
    axes = fig.subplots(2, 2)
    fig.subplots_adjust(left=.075, right=.965, bottom=.115, top=.813, hspace=.57, wspace=.23)
    for ax in axes.flat:
        ax.grid(axis="y", color=GRID, lw=.7)
        ax.set_axisbelow(True)
    return fig, axes.flat


def caption(ax, title, x, y):
    ax.set_title(title, loc="left", weight="bold", fontsize=14, pad=13, color=INK)
    ax.set_xlabel(x)
    ax.set_ylabel(y)


def geometry(f):
    fig, (side, front, left, right) = page(
        "Two boundary tilts can give the same central projection",
        "3B.3   /   Synthetic slab   •   100 µm along the outgoing ray   •   18.017° scattering angle   •   Equal scattering per µm")
    v, u = f["v_um"][:], f["u_um"][:]
    rad = np.deg2rad(f.attrs["beta_deg"])
    c, s = np.cos(rad), np.sin(rad)
    t = f.attrs["thickness_um"]/2
    corners = np.array([[-t, -10], [t, -10], [t, 10], [-t, 10]]) @ [[c, s], [-s, c]]
    side.add_patch(Polygon(corners, fc="#f4f7fa", ec="#bdcdda", zorder=0))
    g = f["pitch_5"]
    for h in g["height_um"][0]:
        side.axhspan(h-.25, h+.25, color="#a0d8d0", lw=0)
    for j, (row, color) in enumerate(zip(v, V_COLORS)):
        d, h = np.array([-t, t])*c-row*s, np.array([-t, t])*s+row*c
        side.plot(d, h, c=color, lw=2.3)
        centers = g["height_um"][0]
        ts = (centers-row*c)/s
        inside = abs(ts) <= t
        side.scatter(ts[inside]*c-row*s, centers[inside], c=color, s=32,
                     edgecolors="white", lw=.7, zorder=4)
        side.text(d[-1]+1.3, h[-1], f"{row:+g}" if row else "0", color=color, va="center",
                  bbox=dict(fc="white", ec="none", pad=.6))
    side.set(xlim=(-57, 58), ylim=(-26, 26))
    side.set_aspect("equal", adjustable="box")
    side.text(-54, 21, "Row offset v (µm) at right", color=MUTED, fontsize=10)
    caption(side, "A    Horizontal sheets intersect three rays", "Incident beam coordinate D (µm)", "Sheet height H (µm)")
    h = np.linspace(-16, 16, 100)
    slope = f["continuous/height"].attrs["b"]
    front.fill_betweenx(h, -15, h*slope, color=A, alpha=.11)
    front.fill_betweenx(h, h*slope, 15, color=B, alpha=.11)
    front.axvline(0, ls="--", lw=2.1, color=INK, label="Depth tilt")
    front.plot(h*slope, h, color=B, lw=2.3, label="Height tilt")
    front.text(-11, 1, "A", color=A, fontsize=22, weight="bold")
    front.text(10, -3, "B", color=B, fontsize=22, weight="bold")
    front.set(xlim=(-15, 15), ylim=(-16, 16))
    front.legend(loc="upper left", fontsize=10)
    caption(front, "B    Boundary position at fixed D = 0", "Transverse position U (µm)", "Sheet height H (µm)")
    for ax, key, title in [(left, "depth", "C    Depth tilt only"), (right, "height", "D    Height tilt only")]:
        true = f[f"continuous/{key}/truth_um"][:]
        sampled = g[f"{key}/estimate_um"][0]
        for i, (row, color) in enumerate(zip(v, V_COLORS)):
            frac = true[i, :, 1]/true[i].sum(-1)
            est = sampled[i, :, 1]/sampled[i].sum(-1)
            ax.plot(u, 100*frac, c=color, lw=2, label=f"v = {row:g} µm")
            ax.scatter(u[::2], 100*est[::2], facecolor="white", ec=color, s=19, zorder=3)
        ax.set(xlim=(-15.4, 15.4), ylim=(-5, 105))
        ax.legend(loc="upper left", fontsize=9.5)
        caption(ax, title, "Transverse position U (µm)", "B share of signal (%)")
    fig.text(.068, .039, "A   Bands show the 0.5 µm FWHM.     B   Shading follows the height tilt.     C–D   Lines show continuous truth. Circles show sheet estimates at 5 µm spacing.",
             fontsize=10.6, color=MUTED)
    return fig


def sampling(f):
    fig, (rays, bars, compare, angular) = page(
        "Moving the sheet grid by 2.5 µm can hide a short chord",
        "3B.3   /   Height tilt   •   Central row   •   5 µm pitch   •   U = −9 µm   •   B occupies the first 5 µm of a 100 µm ray")
    u = f["u_um"][:]
    i = np.flatnonzero(u == -9).item()
    g = f["pitch_5"]
    example = g["height/example"]
    truth = f["continuous/height/truth_um"][1]
    y = np.array([2., 1., 0.])
    rays.grid(False)
    for level in y:
        rays.barh(level, 100, height=.53, color="#edf2f6")
    rays.barh(2, truth[i, 1], height=.53, color=B)
    rays.barh(2, truth[i, 0], left=truth[i, 1], height=.53, color=A)
    rays.text(2.5, 2, "B", color="white", ha="center", va="center", weight="bold")
    rays.text(52, 2, "A", color="white", ha="center", va="center", weight="bold")
    rad = np.deg2rad(f.attrs["beta_deg"])
    t = np.linspace(0, 100, 3000)
    heights = (t-50)*np.sin(rad)
    for j, phase in enumerate([0, 4]):
        color = [TEAL, GOLD][j]
        level = 1-j
        kept = np.diff(g["support_t_um"][phase, :, 1], axis=1).ravel() > 0
        hs = g["height_um"][phase, kept]
        z = (heights[None, :]-hs[:, None])/g.attrs["sigma_um"]
        response = np.where(abs(z)<=4, np.exp(-z*z/2), 0).sum(0)
        rays.fill_between(t, level-.265, level-.265+.53*response, color=color)
        lengths = g["height/sheet_um"][phase, kept, 1, i]
        bars.bar(hs, lengths[:, 0], 1.45, color=A)
        bars.bar(hs, lengths[:, 1], 1.45, bottom=lengths[:, 0], color=B)
        for h in hs:
            bars.text(h, -.10, "•", ha="center", va="center", color=color, fontsize=16)
        estimated = g["height/estimate_um"][phase, 1]
        compare.plot(u, estimated[:, 1], color=color, lw=2, label=f"Offset {phase*5/8:g} µm")
    rays.axvline(5, color=B, ls=":", lw=1.6)
    rays.set(xlim=(0, 100), ylim=(-.5, 2.5), yticks=y, yticklabels=["Truth", "0 µm", "2.5 µm"])
    caption(rays, "A    Illumination along one ray", "Distance from ray entry (µm)", "Grid offset")
    caption(bars, "B    Individual sheet observations", "Sheet height H (µm)   •   dot color gives offset",
            "Integrated signal (relative)")
    bars.set(ylim=(-.22, 2.25), xticks=np.arange(-15, 16, 5))
    bars.legend(handles=[Patch(color=A, label="A"), Patch(color=B, label="B")], loc="upper right", ncol=2)
    compare.plot(u, truth[:, 1], color=INK, lw=1.8, ls="--", label="Continuous")
    compare.axvline(-9, ymax=.63, color="#8195a6", lw=1, ls=":")
    compare.scatter([-9]*3, [g["height/estimate_um"][p, 1, i, 1] for p in [0, 4]]+[truth[i, 1]],
                    color=[TEAL, GOLD, INK], s=45, zorder=4)
    compare.set(xlim=(-15, 15), ylim=(-5, 120))
    compare.legend(loc="upper left", fontsize=10)
    caption(compare, "C    Weighted sums across the full row", "Transverse position U (µm)", "B signal (relative)")
    grid = f["phi_mu_deg"][:]
    mu = grid[1].mean(axis=0)
    lines = [(example["continuous"][i], INK, "Continuous", "--"),
             (example["estimate"][0, i], TEAL, "Offset 0 µm", "-"),
             (example["estimate"][1, i], GOLD, "Offset 2.5 µm", "-")]
    for line, color, name, ls in lines:
        angular.plot(mu, line.reshape(grid.shape[1:]).sum(0), lw=2, color=color,
                     marker="o", ms=4, label=name, ls=ls)
    angular.set(xlim=(12., 13.), ylim=(-1, None))
    angular.legend(loc="upper left", fontsize=10)
    caption(angular, "D    Angular signal at U = −9 µm", "Mean μ per motor column (degrees)", "Signal summed over φ")
    fig.text(.065, .039, "A–B   The two grids are separate scans.     C–D   Each sum is weighted by pitch / beam area. The close 30/31 templates have equal scattering per µm.",
             fontsize=10.7, color=MUTED)
    return fig


def sections(f):
    """Compare true horizontal sections with the three sampled detector rows."""
    fig = Figure(figsize=(15, 11), facecolor="white")
    axes = fig.subplots(3, 3, sharex=True, sharey=True)
    fig.subplots_adjust(left=.18, right=.955, bottom=.15, top=.81, wspace=.12, hspace=.20)
    fig.text(.052, .94, "How the boundary changes between horizontal sheets",
             fontsize=22, color=INK, weight="bold")
    fig.text(.052, .895, "Shading shows the true section at each sheet center. Dots show the A and B contributions integrated through the finite beam.",
             fontsize=12.5, color=MUTED)
    rad = np.deg2rad(f.attrs["beta_deg"])
    c, s = np.cos(rad), np.sin(rad)
    g = f["pitch_5"]
    colors = LinearSegmentedColormap.from_list("ab", [A, "#eee4fa", B])
    u = f["u_um"][:]
    for i, (name, title, note) in enumerate([
            ("depth", "Depth tilt", "Fixed across H"),
            ("height", "Height tilt", "Moves with H"),
            ("parallel", "Parallel to ray", "Moves with H\nNo mixing on a ray")]):
        plane = f[f"continuous/{name}"].attrs
        fig.text(.034, .72-.232*i, title, fontsize=13, weight="bold", color=INK)
        fig.text(.034, .692-.232*i, note, fontsize=10.5, va="top", color=MUTED)
        for k, height in enumerate([-5, 0, 5]):
            ax = axes[i, k]
            if i == 0:
                ax.set_title(f"Sheet height H = {height:g} µm", pad=12, fontsize=14, weight="bold")
            if i == 2:
                ax.set_xlabel("Transverse position U (µm)")
            j = int(np.flatnonzero(g["height_um"][0] == height)[0])
            d = np.array([-38, 38])
            edge = plane["a"]*d + plane["b"]*height
            ax.fill_betweenx(d, -15, edge, color=A, alpha=.14)
            ax.fill_betweenx(d, edge, 15, color=B, alpha=.14)
            ax.plot(edge, d, color=INK, lw=1.6)
            # Evaluate D at the sheet center for a ray with object coordinate v.
            depth = (height*c-f["v_um"][:])/s
            raw = g[f"{name}/sheet_um"][0, j]
            share = raw[..., 1]/raw.sum(axis=-1)
            dots = ax.scatter(np.tile(u, 3), np.repeat(depth, len(u)), c=share.ravel(),
                              cmap=colors, vmin=0, vmax=1, s=22, ec="white", lw=.35, zorder=4)
            ax.set(xlim=(-15, 15), ylim=(-38, 38), yticks=[-30, 0, 30])
            ax.grid(False)
    fig.text(.131, .48, "Beam depth D (µm)", rotation=90, ha="center", va="center", fontsize=12)
    scale = fig.colorbar(dots, cax=fig.add_axes([.182, .052, .25, .014]), orientation="horizontal")
    scale.set_ticks([0, .5, 1], labels=["A only", "Equal", "B only"])
    fig.text(.48, .046, "Three rows at v = −5, 0 and +5 µm. Equal scattering. No interpolation between rows.",
             color=MUTED, fontsize=11)
    return fig


def digest(path):
    if path.resolve(strict=True) != path:
        raise ValueError("Linked input")
    return hashlib.sha256(path.read_bytes()).hexdigest()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    args = parser.parse_args()
    run = args.run.resolve(strict=True)
    if run.parent != ROOT/"results/synthetic":
        parser.error("Expected a synthetic run")
    report = {"source": digest(Path(__file__).resolve()), "summary": digest(run/"summary.json"),
              "matplotlib": mpl.__version__}
    meta = json.loads((run/"summary.json").read_text())
    if meta["schema"] != "s05-sheets-1" or meta["sheets_sha256"] != digest(run/"sheets.h5"):
        raise ValueError("Unexpected or changed sheet product")
    out = run/"figures"
    out.mkdir()
    with h5py.File(run/"sheets.h5", "r") as f:
        for draw in (geometry, sections, sampling):
            path = out/(draw.__name__+".png")
            with path.open("xb") as stream:
                draw(f).savefig(stream, dpi=144, format="png")
            report[path.name] = digest(path)
    with (out/"manifest.json").open("x") as fp:
        json.dump(report, fp, indent=2)
