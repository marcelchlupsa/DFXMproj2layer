"""Essential projection recovery and failure panels for the 3C report."""
import argparse
import csv
import json
from pathlib import Path
import sys

import h5py
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from s05_noise import RUNS, digest, identity, save

BLUE, RED, INK, GRAY = "#0062a8", "#c74a20", "#142f44", "#667b8b"


def export(fig, path):
    with path.open("xb") as fp:
        fig.savefig(fp, dpi=155, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def trial(g, r=0):
    return g[f"s35/r{r}"]


def cube_plot(f, dest):
    g = f["cube"]
    x, grid = g["x"][:], f["phi_mu_deg"][:]
    fig = plt.figure(figsize=(11, 7), layout="constrained")
    layout = fig.add_gridspec(2, 3, height_ratios=[1, 1.1])
    fig.suptitle("Two contributions under one maximum at U = 8 µm", weight="bold", fontsize=17)
    axes = []
    for j, pos in enumerate([0, 8, 30]):
        ax = fig.add_subplot(layout[0, j])
        axes.append(ax)
        idx = np.where(x == pos)[0][0]
        im = trial(g)["observations/signed"][idx]
        use = (grid[0] > 3.02) & (grid[0] < 3.98) & (grid[1] > 12.22) & (grid[1] < 13.37)
        plot = ax.scatter(grid[1][use], grid[0][use], c=im[use], s=245, marker="s",
                          cmap="magma", vmin=-2, vmax=35)
        ax.set(xlim=(12.28, 13.31), ylim=(3.05, 3.95), xlabel="μ (°)", aspect="equal")
        ax.set_title(f"U = {pos} µm   /   " + ["left flank", "held out", "right flank"][j])
        if not j:
            ax.set_ylabel("φ (°)")
        for k, color in enumerate(["cyan", "white"]):
            center = trial(g)["t6/inference/anchors"][k]
            ax.scatter(center[1], center[0], marker="+", s=150, color=color, linewidths=1.7)
    fig.colorbar(plot, ax=axes, shrink=.8, label="Signed intensity (σ)")
    ax = fig.add_subplot(layout[1, :])
    ax.set_title("True contributions and accepted two-component fits   /   35σ row maximum, 6σ detection")
    for j, color in enumerate([BLUE, RED]):
        ax.plot(x, g["truth/weights"][:, j], color=color, lw=2, label=["G0", "G9"][j])
        for r in range(8):
            t = trial(g, r)
            ok = t["t6/inference/state"][:] == 3
            ok[:8] = ok[-8:] = False
            ax.scatter(x[ok], t["t6/inference/coefficients"][:, j][ok]/t.attrs["scale"],
                       s=10, alpha=.35, color=color, label="Blind fits" if j == r == 0 else None)
    for a, b in [(x[0], x[7]), (x[-8], x[-1])]:
        ax.axvspan(a, b, color=GRAY, alpha=.14)
    ax.axvline(8, ls=":", color=INK)
    ax.set(xlim=(x.min(), x.max()), xlabel="U (µm)", ylabel="Integrated signal\n(unit yield per µm)")
    ax.legend(ncol=3, loc="lower right")
    export(fig, dest/"cube.png")


def failures(f, dest):
    fig, axes = plt.subplots(1, 3, figsize=(13, 4), layout="constrained")
    fig.suptitle("When the two-component decision fails", fontsize=16, weight="bold")
    ax = axes[0]
    with (dest.parent/"counts.csv").open() as fp:
        rows = list(csv.DictReader(fp))
    names = ["wide", "close", "half", "cube", "shoulder"]
    for j, snr in enumerate((12, 35)):
        rates = []
        for key in names:
            r = next(r for r in rows if r["case"] == key and r["snr"] == str(snr) and r["threshold"] == "6")
            rates.append(100*int(r["false"] if key=="shoulder" else r["found"]) /
                         int(r["pure"] if key=="shoulder" else r["mixed"]))
        ax.barh(np.arange(5) + .34*(j-.5), rates, height=.31, color=[GRAY, BLUE][j], label=f"{snr}σ")
    ax.set_yticks(range(5), ["Wide", "Close", "B yield ×½", "Cube", "Single\nshoulder"])
    ax.get_yticklabels()[-1].set_color(RED)
    ax.invert_yaxis()
    ax.set(xlim=(0,100), xlabel="Two accepted (%)", title="Detection at 6σ")
    ax.legend(ncol=2, loc="upper center", bbox_to_anchor=(.5, -.15))
    ax = axes[1]
    g = f["shoulder"]
    t = trial(g)
    fit = t["t6/inference"]
    i = 20
    assert fit["state"][i] == 3
    grid = f["phi_mu_deg"][:]
    mu = grid[1].mean(0)
    ax.plot(mu, g["truth/image"][i].sum(0)*t.attrs["scale"], lw=2.4, color=INK, label="True single")
    for j, color in enumerate([BLUE, RED]):
        k = fit["variants"][i, fit["selected"][i], j]
        ax.plot(mu, fit["bank"][j, k].sum(0)*fit["coefficients"][i,j], "o--",
                ms=4, color=color, label=["Fit A", "False B"][j])
    ax.set(xlim=(12.10,12.94), xlabel="μ (°)", ylabel="Sum over φ (σ units)", title="False split   /   35σ")
    ax.legend()
    ax = axes[2]
    g = f["gradient"]
    x = g["x"][:]
    ax.plot(x[11:50], g["truth/centers"][11:50,0,1], color=INK, lw=2, label="True A")
    for r in range(8):
        fit = trial(g, r)["t6/inference"]
        use = (abs(x)<10) & (fit["state"][:]==3)
        ax.scatter(x[use], fit["fitted"][:,0,1][use], s=15, alpha=.5,
                   color=RED, label="Recovered A" if r==0 else None)
    ax.set(xlabel="Transverse position (µm)", ylabel="μ (°)", title="Suppressed gradient   /   35σ")
    ax.legend()
    export(fig, dest/"failures.png")


def run(out):
    dest = out/"score-v2"
    if out.parent != RUNS or dest.resolve()!=dest:
        raise ValueError("Local files only")
    header = json.loads((dest/"score.json").read_text())
    if digest(out/"blind.h5")!=header["parent"] or digest(dest/"counts.csv")!=header["outputs"]["counts.csv"]:
        raise ValueError("Changed input")
    plt.rcParams.update({"axes.spines.top":False, "axes.spines.right":False, "text.color":INK,
                         "axes.labelcolor":INK, "axes.titleweight":"bold", "axes.titlesize":11})
    figures = dest/"figures-v2"
    figures.mkdir()
    with h5py.File(out/"blind.h5") as f:
        cube_plot(f, figures)
        failures(f, figures)
    save(figures/"figures.json", dict(**identity(), code=digest(Path(__file__).resolve()),
         parent=digest(dest/"score.json"), outputs={k:digest(figures/k) for k in ("cube.png","failures.png")}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    run(parser.parse_args().run.resolve(strict=True))
