# Analysis guide

This document explains how the code in this repository maps to the manuscript and how to run it. The [README](../README.md) gives the short version.

## 1. Overview

The study profiles breast tumour cores by CosMx spatial single-cell transcriptomics, from patients exposed or not exposed to GLP-1 receptor agonists, sampled before (Pre) or after (Post) chemotherapy. The code here builds each figure from the processed cell-level tables: cell metadata with cell types, niches and GLP1R+ calls, plus the statistics, differential-expression and enrichment tables behind the figures. All figures use one patient sample per patient and timepoint (`Patient_Sample_Unified`, 27 samples from 30 cores) as the unit.

## 2. Setup

- Software: R 4.3.1 on Linux (Ubuntu 22.04); Python 3 with SPACEc for one step.
- Environment: R package versions are listed in `env/R_packages.tsv`, with the source of each (CRAN, Bioconductor or GitHub). Build the Python environment with `conda env create -f env/spacec_MM.yml` and point `SPACEC_PYTHON` at its interpreter.
- Hardware notes: every runner except the optional spatial redraws finishes in under two minutes. Redrawing the spatial fields of view (`FORCE_SPATIAL=1`) reads the per-core Seurat objects and needs tens of GB of memory.

## 3. Input data

The data will be available from the NCBI Gene Expression Omnibus (GEO DataSets); the accession number will be added once the submission is complete. All paths are relative to `BRCA_GLP1_ROOT` (default: the repository root).

| File or folder | What it is | Expected location | Used by |
|----------------|-----------|-------------------|---------|
| Sample metadata | one row per core: patient, timepoint, GLP-1 exposure, drug, residual cancer burden, inclusion flag | `metadata/in_use/sample_metadata_20260812.csv` | all figures |
| Patient-sample map | core to patient sample (`Patient_Sample_Unified`), with exposure and timepoint | `results/figures/paper_v3/sample_unit/patient_sample_unified_map.csv` | all figures |
| Cell metadata | one row per cell: sample, cell id, quality flag, cell type (`Inst_Celltype`), global centroid coordinates, niche, GLP1R+ flag, patient sample | `results/current_cellmetadata/cellmetadata.parquet` | Supplementary Figure 3f |
| Cell-metadata parts | the same table split by analysis: `cellmetadata__base`, `__niches`, `__pos_cells`, `__paper_sample_unit`, `__umap` (`.parquet`), joined on `Sample` + `Cell_ID` | `results/current_cellmetadata/parts/` | Figure 3a, Supplementary Figure 3e, supplementary spatial maps |
| Cell-type composition | cell-type proportions per core and patient sample | `results/figures/paper_v3/fig_03/Supp_fig/staging/composition_all_cells/master_celltype_proportion_by_drug_table.csv` | Supplementary Figure 3d |
| QC table | every segmented cell with `nCount_RNA`, `nFeature_RNA` and centroids, before the quality filter | `results/data_qc/cellmetadata_all_samples.parquet` | Supplementary Figure 3a, supplementary spatial maps |
| Cell-type replication | per-sample cell-type signature profiles and AUROC | `results/cell_typing/replication_paper_cohort/` | Supplementary Figure 3b,c |
| Niche statistics | niche proportion per core with within- and between-arm tests | `results/figures/cell_anno_prop_stats/combined_niche_within_between_stats_prepost/{pre,post}/` | Figure 4a |
| Niche interfaces | single-niche composition, niche-pair interfaces and SPACEc interface-map pickles | `results/figures/cn_interface_niche/{pre,post}/reproduce_plot/` | Figure 4c, Supplementary Figures 4-5c-f |
| Differential expression | per cell type and timepoint, exposed vs not exposed: full DE tables, top-30 gene lists and Hallmark enrichment | `results/figures/deg_glp1_expo/cell_lv/` | Figure 4d |
| GLP1R+ tables | GLP1R+ composition, association statistics, per-sample rates and contrasts | `results/GLP1R/` | Figure 5 |
| Niche-number elbow | SPACEc k-means distortion for 2-10 niches | `results/spatial_analysis/spacec_cn_elbow_k20_chosen_n5_scores.csv` | Supplementary Figures 4-5a |
| Niche composition | cell-type composition of each niche per arm and timepoint | `results/figures/paper_v3/fig_04/Supp_fig/staging/composition_niche_celltype/` | Supplementary Figures 4-5b |
| Field-of-view queries | selected fields of view for the spatial panels | `results/figures/spatial_zoom_plot/` | Figures 3d, 4b, 5a |
| Per-core Seurat objects | one `.qs` object per core, read only when spatial panels are redrawn | `results/organize_objects/Split_objects/` | Figures 3d, 4b, 5a (optional) |

Figure 3b,c are BioRender schematics: save them as `results/figures/paper_v4/fig_03/panel_B/biorender_export.png` and `panel_C/biorender_export.png`, otherwise a placeholder is drawn. The cohort filter (cores flagged for the paper, minus `Core_3975_slide1`) and all paths are set in `scripts/figures/paper_v3/paper_v3_config.R`.

## 4. Workflow, step by step

Run each step from the repository root. Steps are independent of each other, except that Figure 3 embeds the field-of-view image of panel d. Every runner writes `figure.pdf` and `figure.png` (183 mm wide; PDF via cairo, PNG at 300 dpi), one `panel_X/` folder per panel holding the panel and the `tables/` behind it, and `QUERY.txt` with the inputs, counts and build time.

### Step 1: Figure 3, cohort and tissue overview (`scripts/figures/paper_v3/fig_03/run_fig_03_all.R`)

- Purpose: cohort Sankey diagram (one flow per patient sample), study-design schematics, a field of view at a malignant interface, and cell-type composition by exposure.
- Input: sample metadata, patient-sample map, `cellmetadata__base.parquet` (core list), `results/figures/paper_v4/fig_03/panel_D/figure.png`, `results/figures/paper_v4/fig_03/panel_E/tables/proportion_by_exposure.csv`.
- Output: `results/figures/paper_v4/fig_03/` (`FIG03_OUTPUT_ROOT`).
- Key parameters: panel d is drawn from the YAML config `scripts/figures/paper_v3/fig_03/spatial_zoom/panel_D_paper_v4.yaml` (core, niche-pair interface `3_1` / `1_3`, at least 50 cells per field of view, target 1,500 cells).
- Run: `Rscript scripts/figures/paper_v3/fig_03/run_fig_03_all.R` (about 10 s). To redraw panel d first: `Rscript scripts/figures/paper_v3/spatial_zoom_run.R scripts/figures/paper_v3/fig_03/spatial_zoom/panel_D_paper_v4.yaml` (slow; reads the per-core Seurat object).

### Step 2: Supplementary Figure 3, quality control, annotation and integration (`scripts/figures/paper_v3/fig_03_supp/run_fig_03_supp_finalized.R`)

- Purpose: (a) share of low-quality cells per patient sample; (b) cell-type signature similarity between samples and (c) replication AUROC per cell type against permuted labels; (d) cell-type composition per sample; (e) Harmony UMAP by cell type and by sample; (f) percentage of GLP1R+ malignant cells by residual cancer burden, exposure and drug, with Kruskal-Wallis tests.
- Input: QC table, cell-type replication profiles, cell-type composition, `cellmetadata__umap.parquet`, cell metadata, sample metadata, patient-sample map.
- Output: `results/figures/paper_v4/fig_03_supp/` (`FIG03_SUPP_OUTPUT_ROOT`), including `panel_F/interactive.html`, a self-contained interactive version of panel f.
- Key parameters: low quality = `nCount_RNA < 60` or `nFeature_RNA < 30`; malignant cells = `Inst_Celltype == "Malignancy"`, good quality; panel f tests are exploratory and unadjusted.
- Run: `Rscript scripts/figures/paper_v3/fig_03_supp/run_fig_03_supp_finalized.R` (about 1.5 min). `FORCE_TABLES=1` recomputes the cached panel f tables. `run_fig_03_supp_all.R` in the same folder rebuilds the two-page draft and the cached QC and replication tables first (about 3 min, more with `FORCE_TABLES=1`). `Rscript scripts/figures/paper_v4/fig_03_supp/run_panel_F_html.R` rewrites only the interactive HTML.

### Step 3: Figure 4, niches, interfaces and differential expression (`scripts/figures/paper_v4/fig_04/run_fig_04_all.R`)

- Purpose: (a) proportion of each of the five niches per core, Pre and Post, by exposure; (b) representative fields of view coloured by niche; (c) cell-type composition of single-niche cells and the niche pairs at niche boundaries; (d) lollipop plots of the top differentially expressed genes, exposed vs not exposed, in malignant cells and macrophages, with Hallmark enrichment.
- Input: niche statistics, niche interfaces, differential-expression tables, field-of-view queries; panel b reads the plot cache `results/figures/paper_v4/fig_04/panel_B/cache/panel_b_plots.qs` (`FIG04_SPATIAL_CACHE`).
- Output: `results/figures/paper_v4/fig_04/` (`FIG04_OUTPUT_ROOT`).
- Key parameters: brackets in panel a mark BH-adjusted q < 0.05; panel d shows up to 8 genes per side with adjusted P < 0.05, ranked by |log2 fold change| within each top-30 list; dot size = % of cells expressing the gene in the up-regulated group; colour = -log10 adjusted P, capped at 300.
- Run: `Rscript scripts/figures/paper_v4/fig_04/run_fig_04_all.R` (about 40 s). `FORCE_SPATIAL=1` redraws panel b from the per-core Seurat objects (about 12 min). The cache stores ggplot objects, so redraw it after changing the ggplot2 version.

### Step 4: Figure 5, GLP1R+ cells (`scripts/figures/paper_v4/fig_05/run_fig_05_all.R`)

- Purpose: (a) fields of view with the highest and lowest GLP1R+ fractions per timepoint and exposure; (b) composition of GLP1R+ and GLP1R- cells by cell type and niche; (c) GLP1R+ percentage per sample with group contrasts; (d) GLP1R+ percentage in all cells vs malignant cells within each sample; (e) enrichment of GLP1R+ cells by cell type and niche, for the cohort and per group.
- Input: GLP1R+ tables. The runner stops with a list of missing files unless these exist under `results/GLP1R/`: `panel_F/tables/composition_celltype.csv`, `panel_F/tables/composition_niche.csv`, `panel_G/tables/association_stats.csv`, `tables/unit_level_metrics.csv`, `progression/fig1_overall/tables/unit_values.csv`, `progression/fig1_overall/tables/contrasts.csv`, `progression/fig2_celltype_niche/tables/tile_stats.csv`. Panel a reads `results/figures/paper_v4/fig_05/panel_A/cache/panel_a_plots.qs` (`FIG05_SPATIAL_CACHE`).
- Output: `results/figures/paper_v4/fig_05/` (`FIG05_OUTPUT_ROOT`).
- Key parameters: panel c marks nominal GLMM P < 0.05; odds ratios, P and BH q are in `panel_C/tables/group_contrasts.csv`.
- Run: `Rscript scripts/figures/paper_v4/fig_05/run_fig_05_all.R` (about 35 s; `FORCE_SPATIAL=1` redraws panel a, about 12 min).

### Step 5: Supplementary Figures 4-5, niche definition and interface maps (`scripts/figures/paper_v4/fig_4-5_supp/run_fig_45_supp_all.R`)

- Purpose: (a) k-means distortion for 2-10 niches, with the chosen n = 5; (b) cell-type composition of each niche by arm and timepoint; (c-f) maps of niche combinations (up to three niches) by exposure and timepoint.
- Input: niche-number elbow, niche composition, the SPACEc interface-map pickles `cn_interface_cmap_GLP1_{Exposed,Not_Exposed}.pkl` under `results/figures/cn_interface_niche/{pre,post}/reproduce_plot/`.
- Output: `results/figures/paper_v4/fig_4-5_supp/` (`FIG45_SUPP_OUTPUT_ROOT`); the maps are re-rendered into `panel_{C..F}/render/map.png`, with a shared key in `panel_C/key_c-f.{pdf,png}`.
- Key parameters: k = 20 nearest neighbours; the top 30 combinations by pooled frequency are drawn; node area = frequency x 10,000 pt²; * marks the 20 most frequent combinations.
- Run: `SPACEC_PYTHON=/path/to/spacec/python Rscript scripts/figures/paper_v4/fig_4-5_supp/run_fig_45_supp_all.R` (about 30 s). The maps are drawn by `scripts/figures/paper_v4/fig_4-5_supp/render_cn_interface_maps.py` with `scripts/figures/cn_interface_cmap_plot.py`.

### Step 6: Supplementary spatial maps (`scripts/figures/paper_v4/fig_supp/run_fig_supp_all.R`)

- Purpose: two pages with one tile per patient sample (cores of two-core samples side by side), grouped by exposure and timepoint: tissue maps coloured by cell type (page 1) and by `nCount_RNA` (page 2).
- Input: `cellmetadata__base.parquet` (good-quality cells with `Inst_Celltype`), QC table (all segmented cells).
- Output: `results/figures/paper_v4/fig_supp/` (`FIG_SUPP_OUTPUT_ROOT`): `figure_page_1` and `figure_page_2` (`.pdf`, `.png`), `panel_A/`, `panel_B/`.
- Key parameters: log10 `nCount_RNA` on one shared viridis scale between the cohort 1st and 99th percentiles, values outside squished; 1:1 coordinates; point size adapts to cell density.
- Run: `Rscript scripts/figures/paper_v4/fig_supp/run_fig_supp_all.R` (about 1 min).

## 5. Mapping to the manuscript

| Manuscript item | Script | Output file |
|-----------------|--------|-------------|
| Figure 3 | `scripts/figures/paper_v3/fig_03/run_fig_03_all.R` | `results/figures/paper_v4/fig_03/figure.pdf` |
| Supplementary Figure 3 | `scripts/figures/paper_v3/fig_03_supp/run_fig_03_supp_finalized.R` | `results/figures/paper_v4/fig_03_supp/figure.pdf` |
| Supplementary Figure 3f (interactive) | `scripts/figures/paper_v4/fig_03_supp/run_panel_F_html.R` | `results/figures/paper_v4/fig_03_supp/panel_F/interactive.html` |
| Figure 4 | `scripts/figures/paper_v4/fig_04/run_fig_04_all.R` | `results/figures/paper_v4/fig_04/figure.pdf` |
| Figure 5 | `scripts/figures/paper_v4/fig_05/run_fig_05_all.R` | `results/figures/paper_v4/fig_05/figure.pdf` |
| Supplementary Figures 4-5 | `scripts/figures/paper_v4/fig_4-5_supp/run_fig_45_supp_all.R` | `results/figures/paper_v4/fig_4-5_supp/figure.pdf` |
| Supplementary spatial maps | `scripts/figures/paper_v4/fig_supp/run_fig_supp_all.R` | `results/figures/paper_v4/fig_supp/figure_page_{1,2}.pdf` |

## 6. Reproducibility notes

- Random seeds: the drawing order of cells in the UMAP panel (`set.seed(42)` in `scripts/figures/paper_v3/fig_03_supp/build_supp_umap.R`) and in the supplementary spatial maps (`FIGSUPP_SEED` in `scripts/figures/paper_v4/fig_supp/figsupp_common.R`), the subsample of 200,000 cells drawn for large cores in the Figure 4b overviews (`set.seed(1)` in `scripts/figures/paper_v3/fig_prepost_combined/shared/spatial_fov_helpers.R`), and the jitter in Figure 5c (`seed = 1`). None of these affects a table.
- Expected runtime: about 5 min for all six figures from cached inputs; about 25 min more when both spatial caches are redrawn.
- Known sources of small numerical differences: none known for the tables. Rasterised point layers (scattermore) can differ slightly between graphics devices and package versions.

## 7. Version history

| Version | Date | Changes |
|---------|------|---------|
| v1.0.0 | 2026-12-05 | Initial release accompanying the submitted manuscript |
