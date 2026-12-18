"""Render the TF57 sweep and two diagnostic slope subtractions from archived moments."""

import argparse
import csv
import hashlib
from importlib.metadata import version
import json
from pathlib import Path
import platform
import sys

import h5py
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt, colors
from matplotlib.transforms import Bbox
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from dfxmproj2layer.scan import object_pixel_um
from dfxmproj2layer.strain import aperture_gradient, fit_strain_rows


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_sweep(paths):
    with h5py.File(paths[0], "r") as f:
        angles = f["ccmth_deg"][:]
        signal = f["ccmth_profile"][:].astype(float)
        valid = f["valid"][:]
        strain = f["interior_microstrain"][:]
        reference = float(f.attrs["reference_ccmth_deg"])
        if (signal.shape != (256, 256, 11) or f.attrs["binning"] != 4
                or not np.all(np.diff(angles) > 0) or np.min(signal) < 0):
            raise ValueError("Expected the TF57 redo 4 × 4 sweep in increasing ccmth order")
        np.testing.assert_array_equal(np.isfinite(strain), f["interior"][:])
        np.testing.assert_allclose(signal.sum(axis=-1), f["integrated"][:], rtol=1e-6)
        centroid = f["ccmth_com_deg"][:]
        calculated = 1e6 * np.deg2rad(centroid - reference) / np.tan(np.deg2rad(reference))
        use = np.isfinite(strain)
        np.testing.assert_allclose(calculated[use], strain[use], rtol=0, atol=1e-8)
    totals = signal[valid].sum(axis=0)
    profile = np.loadtxt(paths[1], delimiter=",", skiprows=1)
    np.testing.assert_allclose(profile[:, 1], angles, atol=1e-9, rtol=0)
    np.testing.assert_allclose(profile[:, 2], totals, atol=0.001, rtol=0)
    with paths[2].open(encoding="utf-8", newline="") as stream:
        g = next(csv.DictReader(stream))
    if g["scan"] != "8.1" or abs(float(g["ccmth"]) - angles[7]) > 1e-6:
        raise ValueError("Expected scan 8.1 projection geometry")
    x, angle = float(g["obx"]), float(g["obpitch"])
    p = object_pixel_um(float(g["pitch_um"]), int(g["binning"]), float(g["optic"]),
                        float(g["mainx"]), x)
    length = x / np.cos(np.deg2rad(angle))
    model = -aperture_gradient(p, length, angle)
    fit = fit_strain_rows(strain)
    center = (fit.row[0] + fit.row[-1]) / 2
    offset = (4 * np.arange(strain.shape[0]) + 1.5 - center)[:, None]
    maps = [strain, strain - fit.slope * offset, strain - model * offset]
    slopes = [fit.slope]
    for image, gradient in zip(maps[1:], (fit.slope, model)):
        np.testing.assert_array_equal(np.isfinite(image), use)
        refit = fit_strain_rows(image)
        np.testing.assert_allclose(refit.slope, fit.slope - gradient, atol=1e-10, rtol=0)
        slopes.append(refit.slope)
    info = dict(ccmth_deg=angles.tolist(), valid_zsum_counts=totals.tolist(),
                reference_deg=reference, obx_mm=x, two_theta_deg=angle, L_mm=length,
                pitch_um=p, anchor_saved_row=center, fitted_rows=len(fit.row),
                bin_count=int(use.sum()), span_saved_px=float(np.ptp(fit.row)),
                predicted_ue_per_saved_px=model, measured_over_model=fit.slope / model,
                slopes_ue_per_saved_px=dict(zip(("before", "minus_fit", "minus_model"), slopes)),
                assumption="Upward diffraction, inverted image, detector rows down, thin objective",
                fit="Theil–Sen on row medians, minimum 15 interior bins, saved pixel units")
    return signal, valid, maps, fit, info


def perspective(ax, angle, image, bounds, norm):
    """Project a fixed 3D scene. Optical lengths and ray angles are illustrative."""
    a = np.deg2rad(angle)
    axis = np.array([np.cos(a), 0., np.sin(a)])
    up = np.array([-np.sin(a), 0., np.cos(a)])
    side = np.array([0., -1., 0.])
    right = np.array([.8, -.6, 0.])
    forward = np.array([.6, .8, -.15])
    forward /= np.linalg.norm(forward)
    camera = np.stack((right, np.cross(forward, right) * -1, forward))
    lens = 3.25 * axis
    screen = 7.5 * axis
    ink, accent = "#193853", "#a53810"

    def project(points):
        xyz = np.asarray(points) @ camera.T
        return xyz[..., :2] / (1 + xyz[..., 2:] / 32)

    def face(vertices, color, layer, edge="none", alpha=1, lw=.6):
        ax.fill(*project(vertices).T, fc=color, ec=edge, alpha=alpha, lw=lw, zorder=layer)

    def path(vertices, color, layer, lw=1, ls="-"):
        ax.plot(*project(vertices).T, color=color, lw=lw, ls=ls, zorder=layer)

    ax.set(xlim=(-2.2, 6.85), ylim=(-2.22, 5.18), aspect="equal")
    ax.axis("off")
    # Fixed rectangular beam. The illuminated height is identical for every setting.
    def beam(x):
        return np.array([[x, y, z] for y, z in
                         ((-.65, -1.56), (.65, -1.56), (.65, 1.56), (-.65, 1.56))])
    left, right_end = beam(-1.93), beam(.6)
    face(left, "#79c5e4", 1, "#398cb0", .45)
    for k in range(4):
        face([left[k-1], left[k], right_end[k], right_end[k-1]], "#70c2e5", 1, "#348ab0", .24)
    path([[0, 0, 0], [5.85, 0, 0]], "#5297be", 1, 1, "--")
    path([[0, 0, 0], screen], "#6c8293", 1, .8, ":")
    for z in (-1., 0., 1.):
        ax.annotate("", project([-.62, 0, z]), project([-1.9, 0, z]),
                    arrowprops=dict(arrowstyle="->", color="#157da3", lw=1.1), zorder=2)

    # Cylindrical specimen with the same radius and orientation throughout.
    t = np.linspace(0, 2*np.pi, 96)
    ring = .52 * np.stack((np.cos(t), np.sin(t), np.zeros_like(t)), axis=-1)
    def cylinder(z0, z1, dark, light, layer):
        low, high = ring + [0, 0, z0], ring + [0, 0, z1]
        c0, c1 = np.array(colors.to_rgb(dark)), np.array(colors.to_rgb(light))
        for j in np.argsort(-(ring[:-1] @ forward)):
            brightness = (.5 + .5*np.cos(t[j] + 2.55))**4
            color = c0 + brightness * (c1-c0)
            face([low[j], low[j+1], high[j+1], high[j]], color, layer, color, lw=.38)
    cylinder(-1.78, 1.78, "#416076", "#dbe7ed", 3)
    face(ring + [0, 0, 1.78], "#dce7ec", 4, "#3d5b71")
    # Inverted correspondence. The object is vertical, the screen is normal to the ray.
    rows, cols = image.shape
    height = 4.35
    width = height * cols / rows
    def sample(q):
        return np.array([0., 0., 3.12*(q-.5)])
    def detector(q):
        return screen + height*(.5-q)*up
    lo, median, hi = bounds
    cylinder(sample(lo)[2], sample(hi)[2], "#d65313", "#ffda67", 4)

    # A pair of edge rays from one point meets again in the inverted image.
    # Rays from the two band boundaries traverse the objective center.
    for offset in (-.34, .34):
        path([sample(median), lens + offset*up, detector(median)], "#dd7a16", 5, .85)
    for q in (lo, hi):
        path([sample(q), lens, detector(q)], accent, 5, .9)
    face([sample(lo), sample(hi), lens], "#f5a727", 4, alpha=.22)
    face([detector(lo), detector(hi), lens], "#f5a727", 4, alpha=.22)
    pupil = np.cos(t)[:, None]*up + np.sin(t)[:, None]*side
    for depth in (.2, .1, 0., -.1, -.2):
        face(lens + depth*axis + .60*pupil, "#44627d", 6, ink, .94)
    face(lens - .21*axis + .46*pupil, "#b2eff1", 7, "#efffff", .93)
    path([sample(median), lens, detector(median)], "#8d2e0a", 8, 1.25)

    # Draw the measured bins on the plane from their projected corners.
    u, v = np.meshgrid(np.linspace(-width/2, width/2, cols+1),
                       np.linspace(height/2, -height/2, rows+1))
    points = project(screen + u[..., None]*side + v[..., None]*up)
    edge = points[[0, 0, -1, -1], [0, -1, -1, 0]]
    ax.fill(*edge.T, fc="#030205", ec=ink, lw=4, zorder=9)
    ax.pcolormesh(*np.moveaxis(points, -1, 0), image, cmap="inferno", norm=norm,
                  shading="flat", antialiased=False, zorder=10)
    bracket = [detector(q) + (width/2 + gap)*side for q, gap in
               [(lo, .13), (lo, .32), (hi, .32), (hi, .13)]]
    path(bracket, accent, 11, 1.5)
    for x, y, word in [(-1.34, 2.28, "Box beam"), (.05, -2.15, "Cylinder"),
                       (2.16, 2.31, "Objective"), (4.48, 4.98, "Measured Z-sum")]:
        ax.text(x, y, word, fontsize=9.5, ha="center", weight="bold", color=ink)
    ax.text(3.1, -.38, "Transmitted beam", fontsize=9, color="#286b91", ha="center")


def draw(signal, valid, maps, fit, d, output):
    ink, muted, teal, red = "#142f48", "#435d72", "#007970", "#b54822"
    plt.rcParams.update({"font.size": 11, "text.color": ink, "axes.labelcolor": ink,
                         "xtick.color": muted, "ytick.color": muted, "axes.edgecolor": muted,
                         "mathtext.fontset": "dejavusans"})
    w, h = 16, 22.2
    fig = plt.figure(figsize=(w, h))
    def label(x, y, text, size=11, color=ink, bold=False, **kw):
        fig.text(x/w, 1-y/h, text, va="center", color=color, fontsize=size,
                 weight="bold" if bold else "normal", **kw)
    def box(x, y, width, height):
        return fig.add_axes([x/w, 1-(y+height)/h, width/w, height/h])
    def section(y, number, title, x=.45):
        label(x, y, number, 14, teal, True)
        label(x+.42, y, title, 14, ink, True)
    def rule(y):
        fig.add_artist(plt.Line2D([.028, .972], [1-y/h]*2, color="#c9d7df"))

    p, center = d["pitch_um"], d["anchor_saved_row"]
    model = d["predicted_ue_per_saved_px"]
    label(.45, .4, "TF57   /   Vertical strain gradient in the CuAlMn projection", 23, bold=True)
    label(.46, .84, f"The measured gradient is {fit.slope/model:.1%} of the thin-aperture prediction.  "
          "Subtracting the full prediction reverses the residual slope.", 13, muted)
    rule(1.16)
    section(1.47, "01", "Integrated intensity at each ccmth setting")
    label(15.55, 1.47, "41 φ × 40 μ per scan   ·   4 × 4 spatial means   ·   no monitor normalization",
          10.5, muted, ha="right")
    yy, xx = np.where(valid)
    crop = np.s_[yy.min()-5:yy.max()+6, xx.min()-5:xx.max()+6]
    limit = np.percentile(signal[valid], 99.8)
    norm = colors.FuncNorm((lambda x: np.log1p(x/25), lambda y: 25*np.expm1(y)),
                           vmin=0, vmax=limit, clip=True)
    for i, angle in enumerate(d["ccmth_deg"]):
        x = .45 + i * 1.382
        label(x+.64, 1.92, f"{angle:.5f}°", 11, bold=True, ha="center")
        ax = box(x, 2.1, 1.28, 2.05)
        im = ax.imshow(signal[crop][:, :, i], norm=norm, cmap="inferno", interpolation="nearest")
        ax.axis("off")
        label(x+.64, 4.32, f"{d['valid_zsum_counts'][i]/1e6:.3f} M", 10.5, ha="center")
    label(.45, 4.8, "Totals below each map sum valid bins in millions of counts.", 10.5, muted)
    label(7.08, 4.8, "Counts per bin  ·  log scale", 10.5, muted)
    cb = fig.colorbar(im, cax=box(10.08, 4.64, 5.45, .13), orientation="horizontal",
                      ticks=[0, 25, 100, 500, 2000, 5000], extend="max")
    cb.ax.tick_params(labelsize=9)
    rule(5.21)
    section(5.53, "02", "One illuminated volume, three different height bands")
    label(15.55, 5.53, "Perspective schematics   ·   distances and angles exaggerated", 10, muted, ha="right")
    bands = {}
    for j, (i, position) in enumerate([(0, "Upper"), (5, "Middle"), (10, "Lower")]):
        x = .43 + j*5.14
        intensity = signal[:, :, i]
        rows = np.where(valid, intensity, 0).sum(axis=1)
        np.testing.assert_allclose(rows.sum(), d["valid_zsum_counts"][i], rtol=1e-10)
        indices = np.searchsorted(np.cumsum(rows), rows.sum()*np.array([.1, .5, .9]))
        bounds = (indices + .5 - crop[0].start) / (crop[0].stop - crop[0].start)
        bands[f"{i+1}.1"] = (4*indices + 1.5).tolist()
        label(x+2.42, 6.01, f"{d['ccmth_deg'][i]:.5f}°   ·   {position} part of the cylinder", 12,
              bold=True, ha="center")
        perspective(box(x, 6.20, 4.89, 4.00), d["two_theta_deg"], intensity[crop], bounds, norm)
    d["row_quantiles_10_50_90_saved_px"] = bands
    label(.45, 10.52, "Orange bands and brackets mark the middle 80% of valid intensity by detector row. "
          "With one image inversion, the upper band appears low on the detector.", 10.5)
    label(.45, 10.84, "Each screen shows the measured Z-sum on a common intensity scale. "
          "The aperture cutoff is unknown. Local strain and orientation also influence the signal.", 10, muted)
    rule(11.16)
    section(11.50, "03", "How the objective selects rays and creates an apparent strain gradient")
    def bullets(x, title, items):
        label(x, 11.99, title, 12, teal, True)
        for j, item in enumerate(items):
            label(x, 12.45 + .64*j, "•", 15, teal, True)
            label(x+.18, 12.45 + .64*j, item, 10.4, linespacing=1.38)
    bullets(.45, "What changes with ccmth?", [
        "The box beam lights the same part of the cylinder.\nThe monochromator angle α selects wavelength λ.",
        "At the sample, the incidence angle θ is measured\nfrom the crystal planes. Here θ is about 9.01°.",
        "The beam turns through 2θ. For fixed plane spacing d,\na longer wavelength requires a larger turn.",
        "As ccmth rises, steeper rays from lower down\ncan reach the same fixed objective."])
    bullets(5.68, "Which rays get through?", [
        "The dotted line marks the optical axis. A ray’s tilt\nat the lens is measured relative to that axis.",
        "From each point, only a narrow cone of directions\npasses through the lens. Other rays miss or fade.",
        "Numerical aperture (NA) describes this cone.\nIn air, NA ≈ its small half-angle β in radians.",
        "A wider cone can admit light from more heights.\nThe orange bands summarize measured signal."])
    bullets(10.78, "Where does the gradient come from?", [
        "Different heights favor different wavelengths.\nEven uniform crystals can appear strained.",
        "We assume a centered thin lens. L is the distance\nalong the diffracted beam to the lens.",
        "We predict the slope without fitting the cone width.\nThe effective lens distance and NA are uncalibrated.",
        "We assume upward diffraction and one inversion.\nSaved rows increase down the detector."])
    label(.45, 14.95, r"$\lambda=2d\sin\theta$" + "     " + r"$2\theta=" + f"{d['two_theta_deg']:.5f}" + r"^\circ$", 13)
    label(5.68, 14.95, r"$\mathrm{NA}=n\sin\beta$" + "     n ≈ 1 in air", 13)
    label(10.78, 14.95, r"$L=\mathrm{obx}/\cos(2\theta)$" + f" = {d['L_mm']:.2f} mm", 13)
    label(.45, 15.52, r"$Z_i=\sum_{\phi,\mu} I_i \quad \bar\alpha=\sum_i \alpha_i Z_i\,/\,\sum_i Z_i$", 12)
    label(5.68, 15.52, r"$\varepsilon_{\rm app}\simeq 10^6\,(\bar\alpha-\alpha_0)\cot\alpha_0$", 13)
    label(10.78, 15.52, r"$g_{\rm pred}=-10^6\,p\,/\,(2L\tan\theta)$", 13)
    label(.45, 16.02, f"α₀ = {d['reference_deg']:.5f}°   ·   ᾱ is the intensity-weighted mean   ·   "
          f"obx = {d['obx_mm']:.1f} mm   ·   p = {p:.6f} µm per saved pixel   ·   use radians and matching length units", 10.5, muted)
    label(.45, 16.44, r"$\varepsilon_{\rm residual}(r)=\varepsilon_{\rm app}(r)-g\,(r-r_0)$", 12)
    label(5.68, 16.44, f"Subtract the measured or predicted slope g about row {center:.1f}. "
          "Both maps retain the same reference at that height.", 10.5, muted)
    rule(16.79)
    section(17.12, "04", "Relative strain before and after subtraction")
    section(17.12, "05", "Measured and predicted gradients", 8.55)
    slopes = list(d["slopes_ue_per_saved_px"].values())
    for i, title in enumerate(["Before", "Measured removed", "Predicted removed"]):
        x = .46 + 2.51*i
        label(x+1.14, 17.58, title, 11.5, bold=True, ha="center")
        ax = box(x, 17.81, 2.28, 3.46)
        ax.set_facecolor("#e9eff3")
        im = ax.imshow(maps[i][crop], cmap="RdBu_r", vmin=-1600, vmax=1600,
                       interpolation="nearest")
        ax.set(xticks=[], yticks=[])
        ax.spines[:].set_visible(False)
        if not i:
            length = 50/(4*p)
            ax.plot([6, 6+length], [191]*2, lw=3, color=ink, solid_capstyle="butt")
            ax.text(6, 186, "50 µm", fontsize=9, color=ink, bbox=dict(fc="white", ec="none", pad=1))
        slope = slopes[i] if abs(slopes[i]) > 1e-9 else 0.
        label(x+1.14, 21.48, f"{slope:+.3f} µε/px".replace("-", "−").replace("+0.000", "0.000"),
              11, ha="center", bold=True)
    cb = fig.colorbar(im, cax=box(7.9, 17.86, .12, 3.35), extend="both",
                      ticks=[-1600, -800, 0, 800, 1600])
    cb.ax.tick_params(labelsize=9)
    label(7.96, 17.58, "µε", 11, ha="center")
    label(.46, 21.92, "Same interior mask (gray outside) and color scale. Labels give the fitted row slope.", 10, muted)
    ax = box(9.55, 17.85, 5.95, 2.92)
    ax.spines[["right", "top"]].set_visible(False)
    ax.grid(color="#dee6eb", lw=.75)
    ax.set_axisbelow(True)
    ax.scatter(fit.row, fit.median, color="#758399", s=11, label=f"{len(fit.row)} row medians")
    mid = fit.intercept + fit.slope*center
    for name, g, color, ls in [("Measured", fit.slope, teal, "-"), ("Predicted", model, red, "--")]:
        ax.plot(fit.row, mid + g*(fit.row-center), color=color, lw=2.2, ls=ls,
                label=f"{name}  {g:.3f} µε/px".replace("-", "−"))
    ax.set(xlabel="Saved detector row  (increases downward)", ylabel="Relative strain (µε)")
    ax.legend(loc="upper right", frameon=False, fontsize=10)
    label(8.9, 21.49, f"Measured   {fit.slope/p:.3f} µε/µm      •      Predicted   {model/p:.3f} µε/µm".replace("-", "−"),
          12, bold=True)
    label(8.9, 21.92, "Theil–Sen fit to row medians. Both lines share the fitted midpoint.", 10, muted)
    with output.open("xb") as stream:
        fig.savefig(stream, format="png", dpi=200)
    with output.with_name("tf57_acceptance.png").open("xb") as stream:
        fig.savefig(stream, format="png", dpi=220, bbox_inches=Bbox.from_extents(0, h-11.12, w, h-5.25))
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("output", type=Path, help="New run directory under results/")
    args = parser.parse_args()
    paths = [(args.data / name).resolve(strict=True) for name in
             ("tf57/TF57_DARLING.h5", "tf57/TF57_profile.csv", "tf57_match/inventory.csv")]
    out = args.output.resolve()
    if not all(path.is_relative_to(ROOT / "data") for path in paths) or out.parent != ROOT / "results":
        parser.error("Keep inputs under data/ and use a new directory directly under results/")
    signal, valid, maps, fit, info = load_sweep(paths)
    out.mkdir()
    png = out / "tf57_strain_summary.png"
    draw(signal, valid, maps, fit, info, png)
    files = paths + [Path(__file__).resolve(), ROOT/"src/dfxmproj2layer/strain.py",
                     ROOT/"src/dfxmproj2layer/scan.py", png, out/"tf57_acceptance.png"]
    info["sha256"] = {path.relative_to(ROOT).as_posix(): digest(path) for path in files}
    info["software"] = {name: version(name) for name in ("numpy", "scipy", "matplotlib", "h5py", "pillow")}
    info["software"]["python"] = platform.python_version()
    with (out / "summary.json").open("x", encoding="utf-8") as stream:
        json.dump(info, stream, indent=2, allow_nan=False)
    print(info["slopes_ue_per_saved_px"], png)


if __name__ == "__main__":
    main()
