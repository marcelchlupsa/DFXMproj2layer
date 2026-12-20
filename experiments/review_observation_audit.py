"""Plot the independent intensity and localization tradeoffs on frozen observations."""
from pathlib import Path
import sys
import csv
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from observation_audit import local, RUNS, METHODS


def review(out):
    def empirical(name):
        with local(out/(name+".csv")).open() as f:
            return [r for r in csv.DictReader(f) if r["noise"] == "empirical"]
    obs = empirical("strata")
    seeds = empirical("seeds")
    fig, axes = plt.subplots(2, 2, figsize=(11, 7), layout="constrained")
    for col, factor in enumerate(["4", "1"]):
        ax, bx = axes[:, col]
        sub = [r for r in obs if r["case"] == "tiltAlt" and r["bin"] == factor and r["cohort"] == "B"]
        for offset, method in enumerate(METHODS):
            rows = {r["stratum"]: r for r in sub if r["method"] == method}
            x = np.arange(5)+.14*(offset-1.5)
            values = np.array([[float(rows[name]["um_"+q]) if name in rows else np.nan for name in
                               ["length0","length1","length2","length3","terminating"]]
                               for q in ["p10","p50","p90"]])
            lo, med, hi = values
            ax.errorbar(x, med, yerr=[med-lo, hi-med], fmt="o", capsize=2, label=method)
        ax.axhline(0, color=".4", lw=.8)
        ax.set_xticks(range(5), ["<5","5-15","15-30","30+","Ends"])
        ax.set(title=f"{factor} x {factor}   |   Matched at 6 sigma", xlabel="Footprint path (um) or termination",
               ylabel="Path error (um), P10 / P50 / P90")
        if not col:
            ax.legend(fontsize=8, ncol=2)
        for cut, style in [("6", "-"), ("3", "--")]:
            groups = {r["region"]:r for r in seeds if r["case"] == "tiltAlt"
                      and r["bin"] == factor and r["cut"] == cut}
            rows = [groups[f"length{a}"] for a in [0, 5, 10, 20, 40]]
            for key, color, label in [("missed","C3","No eligible"),("pure_ok","C0","Pure, single, correct"),
                                      ("mixed_single","C2","Mixed, looks single")]:
                bx.plot([100*int(r[key])/int(r["rays"]) for r in rows], style+"o", color=color,
                        label=label+" ("+cut+")")
        bx.set_xticks(range(5), ["0-5","5-10","10-20","20-40",">40"])
        bx.set(xlabel="Sampled total beta path (um)", ylabel="Share of rays (%)", ylim=(-3, 103))
        if not col:
            bx.legend(fontsize=8, ncol=2)
    fig.suptitle("Inclined staggered plates   /   empirical noise   /   signed and thresholded integrals")
    with (out/"evidence.png").open("xb") as f:
        fig.savefig(f, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    review(local(RUNS/sys.argv[1]))
