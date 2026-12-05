#!/usr/bin/env python3
"""Re-render CN interface maps for Supplementary Figure 4-5 (paper_v4).

Draws each map with cn_map_max3 from scripts/figures/cn_interface_cmap_plot.py (unchanged), then removes the
legends and title, applies one set of axis limits to every map and saves at a fixed figure size with the axes
filling the figure. Node and square sizes are in points, so every map shares one physical scale and the R
assembler can draw a single size key. Writes <render_dir>/map.png and <render_dir>/interface_combo_frequency.csv.

Usage: render_cn_interface_maps.py --figsize W H --node-size-scale S --map PICKLE=RENDER_DIR [--map ...]
"""
from __future__ import annotations

import argparse
import math
import os
import pickle
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.legend import Legend
import pandas as pd

ROUND_6_FIGURES = Path(os.path.join(os.environ.get("BRCA_GLP1_ROOT", "."), "scripts/figures"))
sys.path.insert(0, str(ROUND_6_FIGURES))
import cn_interface_cmap_plot as cmap  # noqa: E402

MAX_COMB_SIZE = 3
TOP_N = 30
SQUARE_SIZE = 800
STACK_STEP = 0.2
PAD_PT = 3.0
# The maps are drawn at ~0.23x in the composite: thin edges and the 11 pt star need boosting to stay visible.
EDGE_ALPHA = 0.4
STAR_FONTSIZE = 22


def draw(payload: dict, figsize: tuple[float, float], node_size_scale: float):
    cnmap_dict = cmap.cnmap_dict_from_pickle(payload)
    cmap.cn_map_max3(
        adata=None,
        cnmap_dict=cnmap_dict,
        cn_col="CN_k20_n5",
        palette=payload["palette"],
        figsize=figsize,
        savefig=False,
        max_comb_size=MAX_COMB_SIZE,
        top_n=TOP_N,
        title="",
        node_size_scale=node_size_scale,
        square_size=SQUARE_SIZE,
        stack_step=STACK_STEP,
        edge_alpha=EDGE_ALPHA,
    )
    fig = plt.gcf()
    ax = fig.axes[0]
    for child in ax.get_children():
        if isinstance(child, Legend):
            child.remove()
    for star in ax.texts:
        star.set_fontsize(STAR_FONTSIZE)
    ax.set_title("")
    ax.axis("off")
    fig.subplots_adjust(left=0, right=1, bottom=0, top=1)
    return fig, ax, cnmap_dict


def marker_extent(ax):
    """Data extent of all marker centres and the largest marker radius (points)."""
    xs, ys, r_max = [], [], 0.0
    for coll in ax.collections:
        offs = coll.get_offsets()
        if len(offs) == 0:
            continue
        xs.extend(offs[:, 0])
        ys.extend(offs[:, 1])
        sizes = coll.get_sizes()
        if len(sizes):
            r_max = max(r_max, math.sqrt(float(max(sizes))) / 2)
    for line in ax.lines:
        xs.extend(line.get_xdata())
        ys.extend(line.get_ydata())
    return min(xs), max(xs), min(ys), max(ys), r_max


def combo_table(cnmap_dict: dict) -> pd.DataFrame:
    freqs = cnmap_dict["simp_freqs"]
    tops = set(cnmap_dict["tops"])
    drawn = freqs[[i for i in freqs.index if len(i) <= MAX_COMB_SIZE]].head(TOP_N).index
    rows = []
    for combo, f in freqs.items():
        ids = [str(c) for c in combo]
        rows.append({
            "niche_ids": "_".join(ids),
            "niches": " + ".join(cmap.format_cn_label(c) for c in ids),
            "n_niches": len(ids),
            "frequency": float(f),
            "top20_star": combo in tops,
            "drawn": combo in drawn,
        })
    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--figsize", type=float, nargs=2, required=True)
    parser.add_argument("--node-size-scale", type=float, required=True)
    parser.add_argument("--map", action="append", required=True, help="PICKLE=RENDER_DIR")
    args = parser.parse_args()
    figsize = tuple(args.figsize)

    jobs = []
    for spec in args.map:
        pkl, out = spec.split("=", 1)
        jobs.append((Path(pkl), Path(out)))

    payloads = [pickle.loads(p.read_bytes()) for p, _ in jobs]
    extents = []
    for payload in payloads:
        fig, ax, _ = draw(payload, figsize, args.node_size_scale)
        extents.append(marker_extent(ax))
        plt.close(fig)

    x0 = min(e[0] for e in extents)
    x1 = max(e[1] for e in extents)
    y0 = min(e[2] for e in extents)
    y1 = max(e[3] for e in extents)
    r = max(e[4] for e in extents) + PAD_PT
    w_pt, h_pt = figsize[0] * 72, figsize[1] * 72
    xpad = r * (x1 - x0) / (w_pt - 2 * r)
    ypad = r * (y1 - y0) / (h_pt - 2 * r)
    xlim, ylim = (x0 - xpad, x1 + xpad), (y0 - ypad, y1 + ypad)

    for payload, (pkl, out) in zip(payloads, jobs):
        fig, ax, cnmap_dict = draw(payload, figsize, args.node_size_scale)
        ax.set_xlim(*xlim)
        ax.set_ylim(*ylim)
        out.mkdir(parents=True, exist_ok=True)
        fig.savefig(out / "map.png", dpi=300, facecolor="white")
        plt.close(fig)
        combo_table(cnmap_dict).to_csv(out / "interface_combo_frequency.csv", index=False)
        print(f"Wrote {out / 'map.png'} (from {pkl})")
    print(f"Shared limits x={xlim}, y={ylim}")


if __name__ == "__main__":
    main()
