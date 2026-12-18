"""A fixed objective and a translating angular profile, with TF57 as a separate comparison."""
import argparse
import hashlib
from importlib.metadata import version
import json
from pathlib import Path
import platform
import sys

import h5py
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Ellipse
import numpy as np
from scipy.signal import fftconvolve

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from dfxmproj2layer.scan import object_pixel_um

INK, MUTED, BLUE, GREEN, GOLD = "#132e46", "#425e71", "#5442af", "#058175", "#d85813"
# All angle offsets in mrad. Height in µm divided by length in mm gives mrad.
STEP = .002
U = np.arange(-1500, 1501) * STEP
COMPONENTS = [(1., -.06, .145), (.43, .20, .085)]  # amplitude, center, sigma
PUPIL_SIGMA = .165


def diffraction(u):
    return sum(a*np.exp(-.5*((u-c)/w)**2) for a, c, w in COMPONENTS)


def acceptance(u):
    return np.exp(-.5*(u/PUPIL_SIGMA)**2)


def response():
    # t = s + h/L. Integral D(v) A(v+t) dv equals (D_reversed * A)(t).
    curve = fftconvolve(diffraction(-U), acceptance(U), mode="same") * STEP
    return np.maximum(curve, 0)


def shifts(alpha, alpha0, theta):
    """Small-angle change of 2θ for a fixed d and monochromator order."""
    return 2e3 * np.tan(theta) / np.tan(np.deg2rad(alpha0)) * np.deg2rad(alpha-alpha0)


def inputs(root):
    import csv
    files = [(root / name).resolve(strict=True) for name in
             ("tf57/TF57_DARLING.h5", "tf57_match/inventory.csv")]
    if not all(f.is_relative_to(ROOT / "data") for f in files):
        raise ValueError("Inputs must stay in data/")
    with files[1].open(encoding="utf-8", newline="") as stream:
        g = next(csv.DictReader(stream))
    with h5py.File(files[0], "r") as f:
        angles = f["ccmth_deg"][:]
        valid = f["valid"][:]
        signal = f["ccmth_profile"][:].astype(float)
        if (signal.shape != (256, 256, 11) or f.attrs["binning"] != 4 or
                g["scan"] != "8.1" or abs(float(g["ccmth"])-angles[7]) > 1e-6
                or not np.all(np.diff(angles) > 0)):
            raise ValueError("Expected TF57 4 × 4 redo sweep")
        np.testing.assert_allclose(signal.sum(axis=2), f["integrated"][:], rtol=1e-6)
    rows = np.where(valid[:, :, None], signal, 0).sum(axis=1)
    theta = np.deg2rad(float(g["obpitch"]))/2
    x = float(g["obx"])
    pitch = object_pixel_um(float(g["pitch_um"]), int(g["binning"]), float(g["optic"]),
                            float(g["mainx"]), x)
    return files, angles, rows, theta, x/np.cos(2*theta), pitch


def bundle(ax, shift, length):
    """Scattering plane viewed along the horizontal transverse direction."""
    ax.set(xlim=(-.36, 1.22), ylim=(-274, 275))
    ax.axis("off")
    # In this compressed view the nominal diffracted direction is horizontal.
    ax.fill_between([-.35, 0], [-89, -180], [271, 180], color="#dbf0fb")
    for z in [-125, -35, 55, 145]:
        ax.annotate("", (-.055, z+14), (-.335, z+87),
                    arrowprops=dict(arrowstyle="->", color="#3385a6", lw=1.2))
    ax.add_patch(Ellipse((0, -180), .126, 21, color="#7d92a4"))
    for i, z in enumerate(np.linspace(-180, 180, 8)[:-1]):
        ax.fill_between([-.063, .063], z, z+360/7, color=plt.cm.Blues([.42,.21,.33,.48,.26,.39,.23][i]))
        ax.plot([-.063, .063], [z, z+6], lw=.55, color="white")
    ax.add_patch(Ellipse((0, 180), .126, 21, fc="#d5e7f2", ec="#325575", lw=.7))
    ax.axhline(0, xmin=.23, xmax=.86, color=MUTED, lw=.7, ls=":")
    ax.plot([1,1], [-212,212], color=INK, lw=4)
    half = length*PUPIL_SIGMA*np.sqrt(2*np.log(2))
    ax.plot([1,1], [-half,half], color="#7cdcc5", lw=7, solid_capstyle="butt")
    ax.plot([1,1], [-half,half], color=GREEN, lw=1.5)
    # A few angular components across the width of the bundle, displayed with soft weights.
    for z in np.linspace(-164, 164, 13):
        for delta in (-.24, 0., .24):
            hit = z + length*(shift+delta)
            weight = acceptance(hit/length) * diffraction(delta)
            ax.plot([.06, 1], [z+.06*length*(shift+delta), hit], lw=.7, color=BLUE,
                    alpha=.27 if delta == 0 else .105)
            if weight > .02:
                ax.plot([.06, 1], [z+.06*length*(shift+delta), hit], color=GOLD,
                        lw=1.65, alpha=min(1., .36+weight))
    ax.text(-.24, -205, "Box beam", ha="center", fontsize=9, color=MUTED)
    ax.text(0, 217, "Pillar", ha="center", fontsize=10, weight="bold")
    ax.text(1.04, 229, "Objective", ha="center", fontsize=10, weight="bold", color=GREEN,
            bbox=dict(facecolor="white", edgecolor="none", pad=1))


def draw(path, angles, rows, theta, length, pitch):
    s = shifts(angles, angles[5], theta)
    curve = response()
    h = np.linspace(-180, 180, 361)
    result = np.interp(s[None, :] + h[:, None]/length, U, curve)
    # Validate the convolution independently on the plotted grid, including both tails.
    pupil = acceptance(U[None, :] + h[:, None]/length)
    direct = pupil @ diffraction(U[:, None] - s[None, :]) * STEP
    error = float(abs(result-direct).max()/direct.max())
    if error > 2e-5:
        raise ValueError(f"Overlap error {error}")
    w, height = 16, 16.6
    plt.rcParams.update({"font.size": 11, "text.color": INK, "axes.labelcolor": INK,
                         "xtick.color": MUTED, "ytick.color": MUTED, "axes.edgecolor": "#99afbc",
                         "axes.spines.top": False, "axes.spines.right": False})
    fig = plt.figure(figsize=(w, height))
    def text(x, y, string, size=11, color=INK, bold=False, **kw):
        fig.text(x/w, 1-y/height, string, fontsize=size, color=color, weight="bold" if bold else
                 "normal", va="center", **kw)
    def panel(x, y, width, size):
        return fig.add_axes([x/w, 1-(y+size)/height, width/w, size/height])
    def section(y, num, name):
        fig.add_artist(plt.Line2D([.03,.97], [1-(y-.32)/height]*2, color="#c6d4dd"))
        text(.5, y, num, 14, GREEN, True)
        text(.96, y, name, 14, bold=True)
    text(.48, .42, "TF57    /    Why a fixed objective sees different heights", 24, bold=True)
    text(.5, .87, "The box beam illuminates the same pillar. Increasing ccmth increases the wavelength, so the diffracted bundle turns upward relative to the fixed lens.", 12, MUTED)
    section(1.48, "01", "The directions change while the specimen and aperture stay put")
    text(15.5, 1.48, "Side view   ·   horizontal optical axis   ·   exaggerated angles", 9.5, MUTED, ha="right")
    for j, i in enumerate((0,5,10)):
        x = .50 + j*5.13
        text(x+2.36, 1.96, f"{angles[i]:.5f}°    /    {['upper','middle','lower'][j]} region favored",
             12, bold=True, ha="center")
        bundle(panel(x, 2.14, 4.80, 2.12), s[i], length)
    text(.5, 4.48, "Violet   Diffracted rays", 11, BLUE, True)
    text(3.10, 4.48, "Orange   Stronger transmission", 11, GOLD, True)
    text(6.7, 4.48, "Green   Lens response at half maximum", 11, GREEN, True)
    text(15.5, 4.48, "Illustrative rays and widths only", 10.5, MUTED, ha="right")
    section(5.1, "02", "At each height, multiply the two angular profiles and add up their overlap")
    text(.5, 5.49, "At a projected height of +155 µm, the same asymmetric diffraction profile slides across the fixed acceptance window.", 11, MUTED)
    for j, i in enumerate((0,5,10)):
        x = .92 + j*5.08
        ax = panel(x, 5.99, 4.25, 1.62)
        d = diffraction(U-s[i])
        a = acceptance(U+155/length)
        ax.fill_between(U, d*a, color="#ff9a45", alpha=.86)
        ax.plot(U, d, color=BLUE, lw=2)
        ax.plot(U, a, color=GREEN, lw=2, ls="--")
        ax.set(xlim=(-1.45,1.45), ylim=(0,1.16), xticks=[-1,-.5,0,.5,1], yticks=[0,.5,1])
        ax.text(.5, 1.09, f"Shift   {s[i]:+.3f} mrad".replace("-", "−"), transform=ax.transAxes,
                ha="center", fontsize=10, weight="bold")
        ax.set_xlabel("Outgoing angle offset u  (mrad)")
        if not j:
            ax.set_ylabel("Relative weight")
        ax.tick_params(labelsize=9)
    text(.5, 8.46, r"$D_0(u-s)$   diffraction", 12, BLUE, True)
    text(3.62, 8.46, r"$A(u+h/L)$   acceptance", 12, GREEN, True)
    text(7.02, 8.46, r"$D_0\,A$   product", 12, GOLD, True)
    text(15.5, 8.46, "The shaded area gives the signal from this height.", 11, MUTED, ha="right")
    section(9.08, "03", "Sliding the profiles gives a correlation, or a convolution after reversing one profile")
    ax = panel(1.05, 9.63, 6.20, 1.94)
    for z, color in [(155,BLUE), (0,GREEN), (-155,GOLD)]:
        ax.plot(U, np.interp(U+z/length, U, curve)/curve.max(), color=color, lw=2.25,
                label=f"{z:+d} µm".replace("-", "−"))
        ax.scatter(s, np.interp(s+z/length, U, curve)/curve.max(), s=18, color=color, zorder=4)
    ax.set(xlim=(-1.12,1.12), ylim=(0,1.12), xlabel="Shift s of the nominal scattering angle  (mrad)",
           ylabel="Relative signal")
    ax.legend(loc="upper center", ncol=3, frameon=False, bbox_to_anchor=(.5,1.22), fontsize=10)
    ax.grid(alpha=.19)
    text(7.95, 9.68, r"$I(h,s)=\int D_0(u-s)\,A(u+h/L)\,du$", 16)
    text(7.95, 10.25, r"$I(h,s)=(D_0^{\rm rev} * A)(s+h/L)$" + r"     $D_0^{\rm rev}(v)=D_0(-v)$", 14)
    text(7.95, 10.84, "Each curve follows one projected height h. Dots mark the 11 scan settings.\n"
         "Higher points require a shallower ray to reach the center of the lens.", 11, MUTED, linespacing=1.45)
    text(7.95, 11.50, "With a fixed profile shape, increasing s moves the strongest overlap down.\n"
         "If the subgrain mix changes with height, each height has its own curve.", 11, MUTED, linespacing=1.45)
    section(12.47, "04", "The moving band in the model and in the measured TF57 sweep")
    text(15.48, 12.47, "Each panel uses its own global maximum. No per-scan scaling.", 10, MUTED, ha="right")
    for j, (title, data) in enumerate([("Illustrative model   /   uniform illumination", result),
                                      ("TF57   /   measured Z-sum over valid columns", rows)]):
        x = 1.12 + 7.35*j
        text(x, 12.94, title, 11.5, bold=True)
        ax = panel(x, 13.22, 6.35, 2.07)
        extent = 180.5 if not j else 512*pitch
        im = ax.imshow(data/data.max(), extent=(-.5,10.5,-extent,extent), origin="lower",
                       cmap="inferno", vmin=0, vmax=1, interpolation="nearest", aspect="auto")
        ax.set(xticks=[0,2,5,8,10], xticklabels=[f"{angles[i]:.5f}°" for i in (0,2,5,8,10)],
               ylabel="Projected height (µm)", ylim=(-180,180), xlabel="ccmth", yticks=[-150,-75,0,75,150])
        ax.tick_params(labelsize=9.5)
    bar = fig.colorbar(im, cax=panel(15.07,13.22,.13,2.07), ticks=[0,.5,1])
    bar.ax.tick_params(labelsize=9)
    text(.5, 16.06, "Height is positive upward in the object plane. Measured rows increase downward on the detector. The comparison assumes one image inversion.", 10.5, MUTED)
    text(.5, 16.37, f"Thin-lens distance L = {length:.2f} mm. The middle setting defines zero shift for illustration. "
         "The diffraction widths and lens acceptance are synthetic. No parameters were fitted.", 10.5, MUTED)
    with path.open("xb") as f:
        fig.savefig(f, format="png", dpi=200)
    plt.close(fig)
    return dict(max_error_relative_to_peak=error, shift_mrad=s.tolist(), ccmth_deg=angles.tolist(),
                length_mm=length, pitch_um=pitch, theta_rad=theta, components_mrad=COMPONENTS,
                pupil_sigma_mrad=PUPIL_SIGMA, step_mrad=STEP, valid_totals=rows.sum(axis=0).tolist(),
                convention="Positive projected height toward increasing detector rows. Scan 6.1 sets s=0.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    out = args.output.resolve()
    if out.parent != ROOT/"results":
        parser.error("Choose a new directory directly under results/")
    files, *parameters = inputs(args.data)
    out.mkdir()
    png = out / "tf57_angular_overlap.png"
    info = draw(png, *parameters)
    files.extend([Path(__file__).resolve(), ROOT/"src/dfxmproj2layer/scan.py", png])
    info["sha256"] = {f.relative_to(ROOT).as_posix(): hashlib.sha256(f.read_bytes()).hexdigest()
                      for f in files}
    info["software"] = {name: version(name) for name in ("numpy","scipy","matplotlib","h5py")}
    info["software"]["python"] = platform.python_version()
    with (out / "overlap.json").open("x", encoding="utf-8") as f:
        json.dump(info, f, indent=2, allow_nan=False)
    print(png, info["max_error_relative_to_peak"])


if __name__ == "__main__":
    main()
