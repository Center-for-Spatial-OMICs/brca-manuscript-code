#!/usr/bin/env python3
"""CN interface map from precomputed niches parquet (no build_cn_map)."""
from __future__ import annotations

import argparse
import os
import pickle
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.ioff()

import pandas as pd

from spacec.tools._general import tl_build_graph_CN_comb_map

# Match Round_6/scripts/utils/spatial_vis_helpers.R (Kelly 0-4)
CN_NAME_BY_ID: dict[str, str] = {
    "0": "Epithelial_env",
    "1": "Malignancy_env",
    "2": "Plasmoblast_env",
    "3": "Malignancy_high",
    "4": "MacrophageFibroblast_env",
}

# Match Round_6/scripts/utils/spatial_vis_helpers.R NICHE_COLORS
NICHE_COLORS = {
    "0": "orange",
    "1": "#803E75",
    "2": "#98df8a",
    "3": "#d62728",
    "4": "#6baed6",
}


def format_cn_label(cn_id: str) -> str:
    cn_id = str(cn_id).strip()
    if cn_id not in CN_NAME_BY_ID:
        raise ValueError(f"Unknown CN id for legend: {cn_id!r}")
    return CN_NAME_BY_ID[cn_id]

BASE_PARQUET = Path(
    os.path.join(os.environ.get("BRCA_GLP1_ROOT", "."), "results/current_cellmetadata/parts/cellmetadata__base.parquet")
)
NICHES_PARQUET = Path(
    os.path.join(os.environ.get("BRCA_GLP1_ROOT", "."), "results/current_cellmetadata/parts/cellmetadata__niches.parquet")
)
SAMPLE_METADATA_CSV = Path(
    os.path.join(os.environ.get("BRCA_GLP1_ROOT", "."), "metadata/in_use/sample_metadata_20260812.csv")
)

NA_TOKEN = "<NA>"


def primary_combo(row: pd.Series) -> tuple[str, ...]:
    s3, s2, s1 = row["CN_interface_s3"], row["CN_interface_s2"], row["CN_interface_s1"]
    if s3 != NA_TOKEN:
        return tuple(s3.split("_"))
    if s2 != NA_TOKEN:
        return tuple(s2.split("_"))
    return (str(s1),)


def load_glp1_exposure() -> pd.DataFrame:
    clinical = pd.read_csv(SAMPLE_METADATA_CSV)
    if "Unnamed: 0" in clinical.columns:
        clinical = clinical.drop(columns=["Unnamed: 0"])
    clinical = clinical.drop_duplicates(subset=["Sample_ID_use"])
    drug_map = {
        "DPP4i exposed": "Exposed",
        "GLP1 exposed": "Exposed",
        "Not exposed": "Not-Exposed",
        "Not exposed (match control group)": "Not-Exposed",
    }
    clinical["Patient_details_drug_2"] = clinical["Patient_details_drug"].astype(str).str.strip().map(drug_map)
    if clinical["Patient_details_drug_2"].isna().any():
        bad = clinical.loc[clinical["Patient_details_drug_2"].isna(), "Patient_details_drug"].unique()
        raise ValueError(f"Unmapped Patient_details_drug: {bad}")
    expo_map = {"Exposed": "GLP1-Exposed", "Not-Exposed": "GLP1-Not-Exposed"}
    clinical["GLP1_expo"] = clinical["Patient_details_drug_2"].map(expo_map)
    return clinical[["Sample_ID_use", "GLP1_expo"]].rename(columns={"Sample_ID_use": "Sample"})


def load_cells_for_exposure(glp1_expo: str, samples_file: Path | None) -> pd.DataFrame:
    if samples_file is not None:
        samples = [s.strip() for s in samples_file.read_text().splitlines() if s.strip()]
        sample_set = set(samples)
    else:
        expo = load_glp1_exposure()
        sample_set = set(expo.loc[expo["GLP1_expo"] == glp1_expo, "Sample"])

    base = pd.read_parquet(BASE_PARQUET, columns=["Sample", "Cell_ID", "qc"])
    niches = pd.read_parquet(
        NICHES_PARQUET,
        columns=["Sample", "Cell_ID", "CN_interface_s1", "CN_interface_s2", "CN_interface_s3"],
    )
    df = base.merge(niches, on=["Sample", "Cell_ID"], how="inner", validate="one_to_one")
    df = df[df["qc"] == "Good quality"]
    df = df[df["Sample"].isin(sample_set)]
    if df.empty:
        raise ValueError(f"No Good quality cells for {glp1_expo}")
    return df


def build_cnmap_dict_from_cells(df: pd.DataFrame) -> dict:
    combos = df.apply(primary_combo, axis=1)
    simp_freqs = combos.value_counts(normalize=True)
    g, tops, e0, e1 = tl_build_graph_CN_comb_map(simp_freqs)
    return {"g": g, "tops": tops, "e0": e0, "e1": e1, "simp_freqs": simp_freqs}


def cnmap_dict_from_pickle(payload: dict) -> dict:
    simp_freqs = payload["simp_freqs"]
    g, tops, e0, e1 = tl_build_graph_CN_comb_map(simp_freqs)
    return {"g": g, "tops": tops, "e0": e0, "e1": e1, "simp_freqs": simp_freqs}


def render_map(
    cnmap_dict: dict,
    palette: dict,
    title: str,
    output_dir: Path,
    stem: str,
    figsize=(15, 10),
) -> None:
    cn_map_max3(
        adata=None,
        cnmap_dict=cnmap_dict,
        cn_col="CN_k20_n5",
        palette=palette,
        figsize=figsize,
        savefig=False,
        max_comb_size=3,
        top_n=30,
        title=title,
        square_size=800,
        stack_step=0.2,
    )
    fig = plt.gcf()
    pdf_path = output_dir / f"{stem}.pdf"
    png_path = output_dir / f"{stem}.png"
    fig.savefig(pdf_path, bbox_inches="tight")
    fig.savefig(png_path, bbox_inches="tight", dpi=300)
    plt.close(fig)
    print(f"Wrote {pdf_path}")
    print(f"Wrote {png_path}")


import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import itertools


def cn_map_max3(
    adata,
    cnmap_dict,
    cn_col,
    palette=None,
    figsize=(18, 10),
    savefig=False,
    output_fname="",
    output_dir="./",
    max_comb_size=3,
    top_n=30,
    title=None,
    node_size_scale=10000,
    square_size=800,
    stack_step=0.18,
    edge_alpha=0.15,
    show_edges=True,
):
    graph = cnmap_dict["g"]
    tops = cnmap_dict["tops"]
    simp_freqs = cnmap_dict["simp_freqs"]

    simp_freqs_filt = simp_freqs[[idx for idx in simp_freqs.index if len(idx) <= max_comb_size]]
    if top_n is not None:
        simp_freqs_filt = simp_freqs_filt.head(top_n)

    kept_nodes = list(simp_freqs_filt.index)
    draw = graph.subgraph(kept_nodes).copy()
    tops_filt = [t for t in tops if t in kept_nodes]
    freq_dict = dict(simp_freqs_filt.items())

    if palette is None:
        if adata is None:
            raise ValueError("palette required when adata is None")
        color_key = f"{cn_col}_colors"
        if color_key not in adata.uns:
            raise ValueError(f"{color_key} not found in adata.uns")

        cn_colors = list(adata.uns[color_key])

        if pd.api.types.is_categorical_dtype(adata.obs[cn_col]):
            cn_vals = list(adata.obs[cn_col].cat.categories)
        else:
            cn_vals = sorted(pd.unique(adata.obs[cn_col].dropna()))

        palette = dict(zip([str(x) for x in cn_vals], cn_colors))
    else:
        palette = {str(k): v for k, v in palette.items()}

    levels = {}
    for n in kept_nodes:
        levels.setdefault(len(n), []).append(tuple(n))

    for k in levels:
        levels[k] = sorted(levels[k], key=lambda x: (-freq_dict[x], x))

    pos = {}

    if 1 in levels:
        lvl1 = sorted(levels[1], key=lambda x: x[0])
        xs = np.arange(len(lvl1), dtype=float)
        for x, n in zip(xs, lvl1):
            pos[n] = (x, 0.0)

    for level in sorted(levels):
        if level == 1:
            continue

        y = -(level - 1) * 1.6
        assigned = []

        for n in levels[level]:
            parent_xs = []

            for parent in itertools.combinations(n, level - 1):
                parent = tuple(parent)
                if parent in pos:
                    parent_xs.append(pos[parent][0])

            if not parent_xs:
                for cn in n:
                    singleton = (cn,)
                    if singleton in pos:
                        parent_xs.append(pos[singleton][0])

            x = np.mean(parent_xs) if parent_xs else len(assigned)
            assigned.append((n, x))

        assigned = sorted(assigned, key=lambda t: t[1])

        min_gap = 0.9
        adjusted = []
        for n, x in assigned:
            if not adjusted:
                adjusted.append((n, x))
            else:
                _, prev_x = adjusted[-1]
                if x - prev_x < min_gap:
                    x = prev_x + min_gap
                adjusted.append((n, x))

        if 1 in levels and adjusted:
            lvl1_xs = [pos[n][0] for n in levels[1]]
            row_xs = [x for _, x in adjusted]
            shift = np.mean(lvl1_xs) - np.mean(row_xs)
            adjusted = [(n, x + shift) for n, x in adjusted]

        for n, x in adjusted:
            pos[n] = (x, y)

    fig, ax = plt.subplots(figsize=figsize)

    node_y_offset = 0.22
    stack_base_offset = 0.55
    square_anchor_offset = 0.16
    dot_anchor_offset = 0.02

    def bottom_of_stack(n, x, y):
        return (x, y + stack_base_offset - square_anchor_offset)

    def top_of_dot(x, y):
        return (x, y - node_y_offset + dot_anchor_offset)

    if show_edges:
        for e0, e1 in draw.edges():
            if e0 in pos and e1 in pos:
                x0, y0 = pos[e0]
                x1, y1 = pos[e1]

                start_x, start_y = bottom_of_stack(e0, x0, y0)
                end_x, end_y = top_of_dot(x1, y1)

                ax.plot(
                    [start_x, end_x],
                    [start_y, end_y],
                    color="black",
                    linewidth=1.1,
                    alpha=edge_alpha,
                    zorder=0,
                )

    for n in kept_nodes:
        x, y = pos[n]
        freq = freq_dict[n]

        ax.scatter(
            x,
            y - node_y_offset,
            s=float(freq) * node_size_scale,
            c="black",
            zorder=2,
        )

        if n in tops_filt:
            ax.text(
                x,
                y - node_y_offset,
                "*",
                fontsize=11,
                color="white",
                ha="center",
                va="center",
                zorder=3,
            )

        for i, cn in enumerate(n):
            ax.scatter(
                x,
                y + stack_base_offset + i * stack_step,
                c=palette[str(cn)],
                marker="s",
                s=square_size,
                zorder=4,
                edgecolors="none",
            )

    legend_patches = [
        mpatches.Patch(color=palette[str(cn_id)], label=format_cn_label(cn_id))
        for cn_id in sorted(palette.keys(), key=lambda x: int(x))
    ]
    legend_cn = ax.legend(
        handles=legend_patches,
        loc="upper left",
        bbox_to_anchor=(1.02, 1.0),
        frameon=False,
        fontsize=10,
        title="CN niche",
        title_fontsize=12,
    )
    ax.add_artist(legend_cn)

    max_freq = float(max(freq_dict.values()))
    legend_freqs = [max_freq / 4, max_freq / 2, max_freq]
    legend_sizes = [f * node_size_scale for f in legend_freqs]

    legend_elements = [
        plt.Line2D(
            [0], [0],
            marker="o",
            color="w",
            label=f"{f:.2%}",
            markerfacecolor="black",
            markersize=(s ** 0.5),
        )
        for f, s in zip(legend_freqs, legend_sizes)
    ]

    ax.legend(
        handles=legend_elements,
        loc="upper left",
        bbox_to_anchor=(1.02, 0.55),
        title="Total frequency",
        frameon=False,
        fontsize=12,
        title_fontsize=14,
    )

    if title is None:
        title = f"CN map, combinations up to size {max_comb_size}"

    ax.set_title(title, fontsize=16)
    ax.axis("off")

    if savefig:
        plt.savefig(f"{output_dir.rstrip('/')}/{output_fname}_CNMap_max3.pdf", bbox_inches="tight")
    else:
        plt.show()



def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--glp1-expo", required=True, help="GLP1-Exposed or GLP1-Not-Exposed")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--stem", required=True)
    parser.add_argument(
        "--title",
        default=None,
        help="Figure title (default: {glp1_expo} CN interface map)",
    )
    parser.add_argument(
        "--title-file",
        type=Path,
        default=None,
        help="Read figure title from first line of this file (overrides --title)",
    )
    parser.add_argument("--samples-file", type=Path, default=None)
    parser.add_argument("--reproduce-pickle", type=Path, default=None)
    parser.add_argument("--pickle-out", type=Path, default=None)
    args = parser.parse_args()

    args.output_dir.mkdir(parents=True, exist_ok=True)
    if args.title_file is not None:
        title = args.title_file.read_text(encoding="utf-8").splitlines()[0].strip()
    elif args.title is not None:
        title = args.title
    else:
        title = f"{args.glp1_expo} CN interface map"

    if args.reproduce_pickle is not None:
        payload = pickle.loads(args.reproduce_pickle.read_bytes())
        cnmap_dict = cnmap_dict_from_pickle(payload)
        palette = payload["palette"]
        title = payload.get("title", title)
    else:
        df = load_cells_for_exposure(args.glp1_expo, args.samples_file)
        cnmap_dict = build_cnmap_dict_from_cells(df)
        palette = dict(NICHE_COLORS)
        payload = {"simp_freqs": cnmap_dict["simp_freqs"], "palette": palette, "title": title}
        if args.pickle_out is not None:
            args.pickle_out.parent.mkdir(parents=True, exist_ok=True)
            args.pickle_out.write_bytes(pickle.dumps(payload))
            print(f"Wrote pickle {args.pickle_out}")

    render_map(cnmap_dict, palette, title, args.output_dir, args.stem)


if __name__ == "__main__":
    main()
