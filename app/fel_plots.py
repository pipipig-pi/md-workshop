"""Render the 2D and 3D FEL panels in a separate Matplotlib process."""

import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.ticker import MaxNLocator
import numpy as np
from scipy.interpolate import griddata


def bin_edges(axis, count):
    if len(axis) == count + 1:
        return axis
    midpoints = (axis[1:] + axis[:-1]) / 2
    return np.concatenate(([axis[0] - (midpoints[0]-axis[0])], midpoints,
                           [axis[-1] + (axis[-1]-midpoints[-1])]))


def draw_2d(style, x, y, energy, colors, folder):
    fig, ax = plt.subplots(figsize=(style["width2"], style["height2"]), layout="constrained")
    nx, ny = len(energy[0]), len(energy)
    xe, ye = bin_edges(x, nx), bin_edges(y, ny)
    heatmap = ax.imshow(energy, origin="lower", extent=(xe[0], xe[-1], ye[0], ye[-1]),
                        aspect="auto", interpolation=style["method2"], cmap=style["cmap2"], norm=colors)
    ax.set(title=style["title2"], xlabel=style["xlabel"], ylabel=style["ylabel"])
    ax.xaxis.set_major_locator(MaxNLocator(nbins=style["xticks2"]))
    ax.yaxis.set_major_locator(MaxNLocator(nbins=style["yticks2"]))
    fig.colorbar(heatmap, ax=ax, label=style["energy_label"])
    fig.savefig(folder / "gibbs_2d.png", dpi=style["dpi2"])
    plt.close(fig)


def draw_3d(style, x, y, energy, colors, folder):
    fig = plt.figure(figsize=(style["width3"], style["height3"]), layout="constrained")
    ax = fig.add_subplot(111, projection="3d")
    xbase, ybase = np.meshgrid(x, y)
    method = style["method3"]
    if method == "none":
        xi, yi, zi = xbase, ybase, energy
    else:
        scale = style["refine"]
        xi, yi = np.meshgrid(np.linspace(x[0], x[-1], len(x) * scale),
                             np.linspace(y[0], y[-1], len(y) * scale))
        zi = griddata((xbase.ravel(), ybase.ravel()), energy.ravel(), (xi, yi), method=method)
    surface = ax.plot_surface(xi, yi, zi, rcount=style["rows"], ccount=style["columns"],
                              cmap=style["cmap3"], norm=colors, linewidth=0, antialiased=True, shade=True)
    if style["projection"]:
        lower = float(np.nanmin(zi))
        ax.contourf(xi, yi, zi, zdir="z", offset=lower, levels=style["contours"],
                    cmap=style["cmap3"], norm=colors, alpha=style["alpha"])
    ax.set(title=style["title3"], xlabel=style["xlabel"], ylabel=style["ylabel"], zlabel=style["energy_label"])
    ax.view_init(elev=style["elevation"], azim=style["azimuth"])
    fig.colorbar(surface, ax=ax, shrink=0.5, aspect=10, pad=0.12, label=style["energy_label"])
    fig.savefig(folder / "gibbs_3d.png", dpi=style["dpi3"])
    plt.close(fig)


def main(path):
    data = json.loads(path.read_text(encoding="utf-8"))
    style = data["style"]
    # Microsoft YaHei is available on supported Chinese Windows installations.
    plt.rcParams["font.family"] = ["DejaVu Sans", "Microsoft YaHei"]
    x, y, energy = (np.asarray(data[name], dtype=float) for name in ("x", "y", "energy"))
    nx, ny = len(energy[0]), len(energy)
    low = float(np.min(energy)) if style["low"] is None else style["low"]
    high = float(np.max(energy)) if style["high"] is None else style["high"]
    if low == high and style["low"] is None and style["high"] is None:
        high = low + 1
    if low >= high:
        raise ValueError(f"色条范围无效（{low:g}–{high:g}）。请核对设置与实际自由能范围。")
    colors = Normalize(low, high)
    draw_2d(style, x, y, energy, colors, path.parent)
    draw_3d(style, np.asarray(data["x_sites"][:nx]), np.asarray(data["y_sites"][:ny]), energy, colors, path.parent)


if __name__ == "__main__":
    main(Path(sys.argv[1]))

