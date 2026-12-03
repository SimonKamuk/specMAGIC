"""
The figure of docs/physics.md that explains the two parallax corrections: a cross-section
from south to north through one cloud layer at 10 km over km 0-30, seen by MTG from the
south (a 20 km shift over Denmark) and lit by the sun at a zenith angle of 60 degrees.

    uv run python docs/figures/parallax.py      # writes parallax.svg next to it
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyBboxPatch, Rectangle

H = 10.0                           # cloud top height, km
CLOUD = (0.0, 30.0)                # true position of the cloud, km
SHIFT_SAT = 20.0                   # satellite parallax over Denmark for 10 km, km
SZA = 60.0
SHIFT_SUN = H * np.tan(np.deg2rad(SZA))   # 17.3 km (spherical: 17.4)
XLIM = (-14, 66)
BAR0 = -3.0                        # where the bars below the ground start

INK, MUTED = "#1f2430", "#5d6475"
CLOUD_FILL, CLOUD_EDGE = "#eef0f4", "#5d6475"
GROUND, CLEAR, SHADE = "#b9cf9a", "#f7dc7a", "#8a93a6"
SAT, SUN = "#2f6db5", "#d9822b"
FILL_HATCH = "#9aa1ad"


def cloud(ax, x0, x1, y=H):
    ax.add_patch(FancyBboxPatch((x0, y - 1.1), x1 - x0, 1.1, boxstyle="round,pad=0,rounding_size=0.5",
                                fc=CLOUD_FILL, ec=CLOUD_EDGE, lw=1.4, zorder=4))


def ground(ax):
    ax.plot(XLIM, [0, 0], color=INK, lw=1.6, zorder=3)
    for x in range(-10, 70, 10):
        ax.plot([x, x], [0, -0.35], color=INK, lw=0.8)
        ax.text(x, -0.9, f"{x}", ha="center", va="top", fontsize=8, color=MUTED)
    ax.text(XLIM[1], -0.9, "km", ha="right", va="top", fontsize=8, color=MUTED)


def strip(ax, y, label, segments):
    """A horizontal bar below the ground: (x0, x1, colour, text, hatched)."""
    ax.text(XLIM[0] + 0.3, y + 0.55, label, ha="left", va="center", fontsize=8.5, color=INK, weight="bold")
    for x0, x1, colour, text, hatched in segments:
        ax.add_patch(Rectangle((x0, y), x1 - x0, 1.1, fc="white" if hatched else colour, ec=INK, lw=0.6,
                               hatch="////" if hatched else None, zorder=2))
        if hatched:
            ax.add_patch(Rectangle((x0, y), x1 - x0, 1.1, fc="none", ec=FILL_HATCH, lw=0, hatch="////", zorder=2))
        if text:
            ax.text((x0 + x1) / 2, y + 0.55, text, ha="center", va="center", fontsize=8, color=INK, zorder=5,
                    bbox=dict(fc="white", ec="none", pad=0.6, alpha=0.85) if hatched else None)


def rays(ax, ground_xs, slope, colour, top=16.5, lw=1.1, ls="-"):
    """Lines that reach the ground at ground_xs, coming from the south (upper left) with dy/dx = -slope."""
    for xg in ground_xs:
        ax.plot([xg - top / slope, xg], [top, 0], color=colour, lw=lw, ls=ls, zorder=1, alpha=0.9)


def bracket(ax, x0, x1, y, text, colour, above=True):
    d = 0.35 if above else -0.35
    ax.plot([x0, x0, x1, x1], [y - d, y, y, y - d], color=colour, lw=1.2)
    ax.text((x0 + x1) / 2, y + (0.25 if above else -0.3), text, ha="center", va="bottom" if above else "top",
            fontsize=8.5, color=colour)


def setup(ax, title):
    ax.set_xlim(*XLIM)
    ax.set_ylim(-11.6, 17)
    ax.set_aspect(1.4)
    ax.axis("off")
    ax.set_title(title, loc="left", fontsize=11.5, color=INK, weight="bold", pad=4)
    ax.text(XLIM[0], 16.4, "south", fontsize=8, color=MUTED, va="top")
    ax.text(XLIM[1], 16.4, "north", fontsize=8, color=MUTED, va="top", ha="right")


fig, (top, bottom) = plt.subplots(2, 1, figsize=(9.2, 10.2))
fig.patch.set_facecolor("white")

# --- Satellite step ---------------------------------------------------------------------
setup(top, "1  Satellite step: put each cloud back above where it is")
slope = H / SHIFT_SAT
rays(top, [CLOUD[0] + SHIFT_SAT, CLOUD[1] + SHIFT_SAT], slope, SAT, lw=1.5)
rays(top, [8.0], slope, SAT, ls=(0, (3, 3)))
# The line of sight from the hidden ground ends at the cloud: the satellite never sees past it
xg, base = 40.0, H - 1.1
xb = xg - base / slope
top.plot([xg, xb], [0, base], color=SAT, lw=1.1, ls=(0, (3, 3)), zorder=1, alpha=0.9)
top.plot(xb, base - 0.05, marker="x", ms=9, mew=2.2, color="#c0392b", zorder=6)
top.text(xb + 0.9, base - 0.9, "blocked", color="#c0392b", fontsize=8, va="top")
cloud(top, *CLOUD)
ground(top)
top.text(-13.5, 14.2, "line of sight\nto MTG", color=SAT, fontsize=8.5, va="center")
top.annotate("", xy=(-9.5, 12.6), xytext=(-6.2, 11.0), arrowprops=dict(arrowstyle="->", color=SAT, lw=1.2))
top.text(15, H + 0.5, f"cloud top, h = {H:.0f} km", ha="center", va="bottom", fontsize=8.5, color=INK)
bracket(top, CLOUD[0], CLOUD[1], 1.0, "T: true position", INK)
top.text(37.6, 3.2, "hidden ground:\nits line of sight\nhits the cloud", ha="center", fontsize=8, color=MUTED)
top.text(7.5, 3.2, "seen under\nthe cloud edge", ha="center", fontsize=8, color=MUTED)
top.annotate("", xy=(15, -5.85), xytext=(35, -3.65), arrowprops=dict(arrowstyle="->", color=SAT, lw=1.6))
strip(top, -3.6, "image", [(BAR0, 0, GROUND, "", False), (0, 20, GROUND, "ground", False),
                           (20, 50, CLOUD_FILL, "A(T): where the image shows the cloud", False),
                           (50, XLIM[1], GROUND, "ground", False)])
strip(top, -7.0, "output", [(BAR0, CLOUD[0], GROUND, "", False),
                            (CLOUD[0], CLOUD[1], CLOUD_FILL, "CAL, GHI/CSR, DNI/CSR_DNI from A", False),
                            (CLOUD[1], 50, None, "hidden: see below", True),
                            (50, XLIM[1], GROUND, "as before", False)])
top.text(XLIM[0] + 0.3, -8.6, "Image pixels hit by more than one line of sight keep the highest cloud; the ground "
         "behind it is hidden. A hidden pixel where the input cloud top height\nhas a cloud takes CAL, GHI/CSR and "
         "DNI/CSR_DNI from the nearest visible cloudy pixel within 50 km (or else keeps its uncorrected value).\n"
         "Any other hidden pixel, and every hidden pixel with a single fixed height, is assumed clear: "
         "CAL 0, GHI = CSR, DNI = CSR_DNI.", fontsize=8, color=MUTED, va="top", linespacing=1.5)

# --- Sun step ----------------------------------------------------------------------------
setup(bottom, "2  Sun step: move the direct beam to where the shadow falls")
slope = 1 / np.tan(np.deg2rad(SZA))
rays(bottom, [CLOUD[0] + SHIFT_SUN, CLOUD[1] + SHIFT_SUN], slope, SUN, lw=1.5)
rays(bottom, [6.0], slope, SUN, ls=(0, (3, 3)))
cloud(bottom, *CLOUD)
ground(bottom)
bottom.text(-13.5, 14.2, f"sun rays\nzenith angle {SZA:.0f}°", color=SUN, fontsize=8.5, va="center")
bottom.add_patch(Rectangle((CLOUD[0] + SHIFT_SUN, 0.02), CLOUD[1] - CLOUD[0], 0.45, fc=SHADE, ec="none",
                           alpha=0.55, zorder=2))
bracket(bottom, CLOUD[0] + SHIFT_SUN, CLOUD[1] + SHIFT_SUN, 1.0, "shadow", INK)
bottom.text(8.6, 3.2, "lit under\nthe cloud edge", ha="center", fontsize=8, color=MUTED)
bottom.text(15, H + 0.5, "cloud, after the satellite step", ha="center", va="bottom", fontsize=8.5, color=INK)
bottom.text(52, 6.4, f"h · tan θ = {SHIFT_SUN:.1f} km\n(spherical Earth: 17.4 km)", ha="center", fontsize=8,
            color=SUN)
strip(bottom, -3.6, "beam before", [(BAR0, CLOUD[0], CLEAR, "1", False),
                                         (CLOUD[0], CLOUD[1], SHADE, "cloud", False),
                                         (CLOUD[1], XLIM[1], CLEAR, "1 (clear)", False)])
strip(bottom, -7.0, "beam after", [(BAR0, SHIFT_SUN, CLEAR, "1: lit edge", False),
                                        (SHIFT_SUN, CLOUD[1] + SHIFT_SUN, SHADE, "the cloud's ratio", False),
                                        (CLOUD[1] + SHIFT_SUN, XLIM[1], CLEAR, "1", False)])
bottom.text(XLIM[0] + 0.3, -8.6, "ratio = DNI / CSR_DNI,   DNI' = CSR_DNI · ratio,   "
            "GHI' = GHI − DNI cos θ + DNI' cos θ.\nThe diffuse part stays with the cloud overhead; "
            "CAL and CSR are unchanged.", fontsize=8, color=MUTED, va="top", linespacing=1.5)

fig.text(0.5, 0.012, "Solid lines pass the edges of the cloud; dashed lines are examples of single points on the "
         "ground.\nCross-section along the direction to the satellite (1) and to the sun (2); "
         "vertical scale exaggerated, drawn flat although the code uses a spherical Earth.",
         ha="center", fontsize=8, color=MUTED, style="italic", linespacing=1.5)
fig.subplots_adjust(left=0.01, right=0.99, top=0.96, bottom=0.045, hspace=0.12)

out = Path(__file__).with_suffix("")
fig.savefig(f"{out}.svg")
