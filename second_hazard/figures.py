"""Static figures for the README, drawn from what run.py computed."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, ListedColormap
from matplotlib.patches import Patch

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, SOFT, GRID, AXIS, NOTHING = "#191919", "#666666", "#e7e7e7", "#c2c2c2", "#efefef"
BLUES = LinearSegmentedColormap.from_list("b", ["#b6d5f8", "#6aabf1", "#257de0", "#1757ac", "#0e3d7e"])

plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": AXIS, "axes.labelcolor": SOFT, "xtick.color": SOFT,
    "ytick.color": SOFT, "text.color": INK, "axes.titlesize": 10, "axes.titlelocation": "left",
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
    "legend.labelcolor": SOFT, "savefig.dpi": 130, "figure.constrained_layout.use": True,
})


def calibration(out, results):
    v = results["validation"]
    fig, ax = plt.subplots(figsize=(4.8, 4.2))
    ax.plot([0, 1], [0, 1], color=AXIS, lw=1)
    for name, color, mark in (("published M1", ORANGE, "s"), ("M1 recalibrated", BLUE, "o")):
        p, y, n = np.array(v["reliability"][name]).T
        ax.plot(p, y, color=color, lw=2, marker=mark, ms=7, mec="white", mew=1.5, label=name)
    ax.set(xlabel="predicted chance of a debris flow", ylabel="share of storms with a debris flow",
           xlim=(0, 1), ylim=(0, 1), title="California storms, one fire held out at a time")
    ax.grid(color=GRID, lw=0.6)
    ax.legend(loc="upper left")
    fig.savefig(out / "calibration.png")
    plt.close(fig)


def zero_maps(out, grids):
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.9), sharex=True)
    labels = {
        "arrival": ("day the product arrives", "When it arrives"),
        "noise": ("error in basin dNBR/1000", "How noisy it is"),
        "prior": ("chance of a debris flow before any image", "What was known already"),
    }
    top = max(np.max(g[2]) for g in grids.values())
    for ax, (key, (ylabel, title)) in zip(axes, labels.items(), strict=True):
        x, y, z = grids[key]
        ax.set_facecolor(NOTHING)
        shown = np.ma.masked_less_equal(z, 1e-12)
        image = ax.pcolormesh(x, y, 100 * shown, cmap=BLUES, vmin=0, vmax=100 * top, shading="nearest",
                              rasterized=True)
        ax.set(xlabel="protection cost / avoidable loss", ylabel=ylabel, title=title)
    axes[0].text(0.88, 215, "grey: exactly zero", ha="right", color=SOFT)
    fig.colorbar(image, ax=axes, label="value, % of season cost", shrink=0.9)
    fig.savefig(out / "zero_value.png")
    plt.close(fig)


def cascade(out, chart):
    treat, loss, panels = chart
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.6), sharey=True)
    colors = [NOTHING, BLUE, ORANGE, AQUA]
    names = ["both accounts say zero", "fire-only account says zero, true value is positive",
             "fire-only account says positive, true value is zero", "both positive"]
    for ax, (ratio, v) in zip(axes, panels.items(), strict=True):
        seen, real = v["first_only"] > 1e-12, v["total"] > 1e-12
        kind = np.select([~seen & ~real, ~seen & real, seen & ~real], [0, 1, 2], 3)
        ax.pcolormesh(treat, loss, kind, cmap=ListedColormap(colors), vmin=-0.5, vmax=3.5,
                      shading="nearest", rasterized=True)
        if (kind == 3).mean() > 0.01 and ratio > 0.3:
            # Severity is worth something everywhere here, so also show where the fuel flag is not.
            ax.contour(treat, loss, (v["fire_use"] > 1e-12).astype(float), [0.5], colors=INK, linewidths=1.2)
            ax.text(0.0024, 0.013, "inside the black lines the\nfuel flag itself has value", color="white")
        ax.set(xscale="log", yscale="log", xlabel="fuel treatment cost / wildfire loss",
               title=f"protection cost ratio {ratio:g}")
    axes[0].set_ylabel("debris-flow loss / wildfire loss")
    fig.legend([Patch(color=c) for c in colors], names, loc="outside lower center", ncols=2)
    fig.savefig(out / "cascade.png")
    plt.close(fig)


def wrong(out, results, curves):
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4), width_ratios=(1.1, 1))
    ax = axes[0]
    for (name, label), color, style in zip(
        (("right model", "right model, right error"),
         ("planner uses published M1", "planner uses published M1"),
         ("planner trusts error 0.055, truth 0.30", "true sensor error 0.30, planner trusts 0.055")),
        (BLUE, ORANGE, AQUA), ("-", "--", "-."), strict=True):
        ax.plot(curves["ratio"], curves[name], color=color, lw=2, ls=style, label=label)
    ax.axhline(0, color=AXIS, lw=1)
    ax.set(xlabel="protection cost / avoidable loss", ylabel="value per unit debris-flow loss",
           title="Simulated season: below zero, the image hurts")
    ax.grid(color=GRID, lw=0.6)
    ax.legend(loc="upper left", fontsize=8)
    ax = axes[1]
    r = results["realised"]
    x = np.array(r["cost_ratio"])
    styles = (("published model", ORANGE, "s", 0.006), ("recalibrated model", BLUE, "o", -0.006))
    for name, color, mark, nudge in styles:
        m, lo, hi = (np.array(r[name][k]) for k in ("mean", "low", "high"))
        ax.errorbar(x + nudge, m, [m - lo, hi - m], color=color, marker=mark, ms=6, lw=0, elinewidth=1.5,
                    mec="white", label=f"{name}, 95% over fires")
    ax.axhline(0, color=AXIS, lw=1)
    ax.set(xlabel="warning cost / avoidable loss", ylabel="cost saved per storm by using burn severity",
           title="Recorded storms, held-out fires")
    ax.grid(color=GRID, lw=0.6)
    ax.legend(loc="upper left", fontsize=8)
    fig.savefig(out / "wrong_model.png")
    plt.close(fig)


def draw(out, results, grids, curves, chart):
    calibration(out, results)
    zero_maps(out, grids)
    cascade(out, chart)
    wrong(out, results, curves)
