"""Draw the TF57 workflow and nominal scattering plane from public summary values."""
from math import radians, tan
from pathlib import Path
import argparse

from matplotlib.figure import Figure
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

ROOT = Path(__file__).resolve().parents[1]
INK, MUTED = "#102c42", "#425b70"
BLUE, GREEN, GOLD = "#175baf", "#007568", "#ab501e"


def workflow():
    fig = Figure(figsize=(15, 11), facecolor="#f6f9fc")
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 1500), ylim=(1100, 0))
    ax.set_axis_off()

    def label(x, y, text, size=13, color=INK, weight="normal"):
        ax.text(x, y, text, va="center", color=color, fontsize=size,
                weight=weight, linespacing=1.38, fontfamily="DejaVu Sans")

    def arrow(x, y, u, v, color=MUTED):
        ax.add_patch(FancyArrowPatch((x, y), (u, v), arrowstyle="-|>",
                                     mutation_scale=15, lw=1.7, color=color,
                                     shrinkA=0, shrinkB=0))

    def box(x, y, title, body, color, width=424):
        ax.add_patch(FancyBboxPatch((x, y), width, 130, boxstyle="round,pad=0,rounding_size=12",
                                    ec="#c7d6e1", fc="white", lw=1.0))
        label(x+20, y+31, title, 15, color, "bold")
        label(x+20, y+84, body, 12.2)

    label(55, 45, "TF57    /    REGISTRATION WORKFLOW", 12, BLUE, "bold")
    label(53, 95, "From a projection peak to candidate locations in PCT", 26, INK, "bold")
    label(55, 150, "A    •    Match the projection to the measured sections", 15, BLUE, "bold")
    box(55, 176, "TF57 scan 8.1  +  48 layers",
        "Order layers by measured samz.\nAlign φ–μ grids on 1,443 settings.", BLUE)
    box(538, 176, "Fit one inclined path",
        "Fit translation and motion with samz.\nUse 1,091 angles for fitting.", BLUE)
    box(1021, 176, "Check the forward projection",
        "Sum weighted layer contributions.\nTest on 352 held-out angles.", BLUE)
    label(55, 353, "B    •    Register the PCT volume to the same sections", 15, GREEN, "bold")
    box(55, 380, "Layer Z-sums  +  tomo3",
        "Recover the MATLAB crop and axes.\nKeep the 0.65 µm PCT voxel pitch.", GREEN)
    box(538, 380, "Fit the volume transform",
        "Start with 15 landmark pairs.\nCompare rigid and affine fits.", GREEN)
    box(1021, 380, "Check internal structure",
        "Compare 11 reserved sections.\nKeep the shear uncertainty visible.", GREEN)
    for y in (241, 445):
        arrow(483, y, 533, y)
        arrow(966, y, 1016, y)

    label(55, 560, "A + B    •    Trace each observation through the two registrations", 15, GOLD, "bold")
    box(55, 589, "Projection pixel and peak",
        "Invert A at each sampled height.\nKeep the local φ–μ profile.", GOLD)
    box(538, 589, "Candidate layer pixels",
        "Check angular and spatial overlap.\nAllow zero, one or several matches.", GOLD)
    box(1021, 589, "Candidate PCT coordinates",
        "Map layer pixels to the fitted grid.\nInvert B and restore the PCT offset.", GOLD)
    arrow(483, 654, 533, 654)
    arrow(966, 654, 1016, 654)
    ax.plot([55, 1445], [759, 759], color="#c7d6e1", lw=1.2)
    label(55, 797, "Why one layer can reach several detector rows", 17, INK, "bold")
    # Laboratory section. Equal display scales make the acute angle physical.
    slope = tan(radians(18.01727))
    for y in (900, 947, 994):
        ax.plot([73, 582], [y, y], color=GREEN, lw=2, alpha=.7)
    for start, color, name in [(1016, BLUE, "Row A"), (1063, GOLD, "Row B")]:
        end = start-530*slope
        arrow(73, start, 603, end, color)
        label(619, end, name, 12, color, "bold")
        for y in (900, 947, 994):
            ax.scatter(73+(start-y)/slope, y, s=68, color=color, ec="white", zorder=5)
    label(255, 1056, "Incident beam direction", 12, GREEN, "bold")
    arrow(490, 1056, 575, 1056, GREEN)
    label(764, 853, "Horizontal lines show sheet centers.", 14, GREEN, "bold")
    label(764, 917, "Each sloping ray reaches a different detector row.\nAt a known height, the row constrains the position\nalong the incident beam.", 13)
    label(764, 1013, "Dots mark possible intersections. A diffraction match\nadds evidence that the population was visible there.", 13, MUTED)
    return fig


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New PNG inside this project")
    dest = parser.parse_args().output.resolve()
    if not dest.is_relative_to(ROOT) or dest.suffix.lower() != ".png":
        parser.error("Choose a new project PNG")
    fig = workflow()
    with dest.open("xb") as stream:
        fig.savefig(stream, format="png", dpi=160)
