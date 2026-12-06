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

#### Figure

**Figure 3. Study cohort and spatial single-cell profiling of breast tumours from GLP-1 receptor agonist-exposed and not-exposed patients.**

![Figure 3a](figures/fig_03/panel_A.png)

**a**, Cohort overview. Each flow is one patient sample, defined as one patient at one timepoint (Patient_Sample_Unified; cores from the same patient and timepoint are pooled), linking patient, timepoint (pre- or post-chemotherapy), GLP-1 receptor agonist exposure and pathological response (residual cancer burden, RCB 0-3). The cohort comprises 27 patient samples (30 CosMx cores) from 21 patients: GLP1-Exposed, 8 pre- and 10 post-chemotherapy; GLP1-Not-Exposed, 4 pre- and 5 post-chemotherapy. Flows are coloured by patient (red, exposed; blue, not exposed).

![Figure 3b](figures/fig_03/panel_B.png)

**b**, Schematic of the study design (BioRender).

![Figure 3c](figures/fig_03/panel_C.png)

**c**, Schematic of the spatial transcriptomics and analysis workflow (BioRender).

![Figure 3d](figures/fig_03/panel_D.png)

**d**, Representative field of view (FOV 244) from a GLP1-Exposed post-chemotherapy core (Core_53145_slide7), with cell segmentation coloured by cell type (colours as in e). The FOV was selected at the interface between malignant and malignancy-high neighbourhoods (Methods).

![Figure 3e](figures/fig_03/panel_E.png)

**e**, Cell-type composition of GLP1-Not-Exposed and GLP1-Exposed tumours, for all cells (top; 1,611,725 and 3,188,285 cells) and for GLP1R+ cells only (bottom; 84,571 and 159,040 cells). Proportions are pooled over all good-quality cells within each exposure arm.

### Step 2: Supplementary Figure 3, quality control, annotation and integration (`scripts/figures/paper_v3/fig_03_supp/run_fig_03_supp_finalized.R`)

- Purpose: (a) share of low-quality cells per patient sample; (b) cell-type signature similarity between samples and (c) replication AUROC per cell type against permuted labels; (d) cell-type composition per sample; (e) Harmony UMAP by cell type and by sample; (f) percentage of GLP1R+ malignant cells by residual cancer burden, exposure and drug, with Kruskal-Wallis tests.
- Input: QC table, cell-type replication profiles, cell-type composition, `cellmetadata__umap.parquet`, cell metadata, sample metadata, patient-sample map.
- Output: `results/figures/paper_v4/fig_03_supp/` (`FIG03_SUPP_OUTPUT_ROOT`), including `panel_F/interactive.html`, a self-contained interactive version of panel f.
- Key parameters: low quality = `nCount_RNA < 60` or `nFeature_RNA < 30`; malignant cells = `Inst_Celltype == "Malignancy"`, good quality; panel f tests are exploratory and unadjusted.
- Run: `Rscript scripts/figures/paper_v3/fig_03_supp/run_fig_03_supp_finalized.R` (about 1.5 min). `FORCE_TABLES=1` recomputes the cached panel f tables. `run_fig_03_supp_all.R` in the same folder rebuilds the two-page draft and the cached QC and replication tables first (about 3 min, more with `FORCE_TABLES=1`). `Rscript scripts/figures/paper_v4/fig_03_supp/run_panel_F_html.R` rewrites only the interactive HTML.

#### Figure

**Supplementary Figure 3. Quality control, cell-type annotation accuracy and data integration of the spatial single-cell cohort, and GLP1R+ malignant cells by pathological response.**

All panels summarise the 27 patient samples (Patient_Sample_Unified: one patient at one timepoint; cores from the same patient and timepoint pooled; 30 CosMx cores). Samples are grouped by GLP-1 receptor agonist exposure and timepoint.

![Supplementary Figure 3a](figures/fig_03_supp/panel_A.png)

**a**, Cell quality control per patient sample. Bars show good-quality (gold) and low-quality (salmon) cells; numbers above bars give the percentage of low-quality cells. Cells were flagged as low quality if nCount_RNA < 60 or nFeature_RNA < 30 (387,040 of 5,187,050 cells, 7.5%; median per sample 4.2%).

![Supplementary Figure 3b](figures/fig_03_supp/panel_B.png)

**b**, Cross-sample similarity of cell-type expression signatures. For every patient sample and cell type, a signature was built from the per-gene AUC of that cell type against all other cells (408 profiles). The heatmap shows Spearman similarity between profiles from different samples (2,000 most variable genes), ordered by cell type; numbers in parentheses are the samples containing each cell type.

![Supplementary Figure 3c](figures/fig_03_supp/panel_C.png)

**c**, Replication of each cell-type annotation across patient samples (MetaNeighbor-style AUROC: how well a profile's similarities to other samples recover the same cell type). Grey band, range of 1,000 label permutations within samples; mean AUROC 0.90 versus 0.50 for the null (empirical P < 0.001); best cross-sample match accuracy 91.4%.

![Supplementary Figure 3d](figures/fig_03_supp/panel_D.png)

**d**, Cell-type composition of each patient sample (good-quality cells); numbers above bars are total cells.

![Supplementary Figure 3e](figures/fig_03_supp/panel_E.png)

**e**, UMAP of 4,800,010 good-quality cells after Harmony integration on patient sample, coloured by cell type (left) and patient sample (right).

![Supplementary Figure 3f](figures/fig_03_supp/panel_F.png)

**f**, Percentage of GLP1R+ cells among malignant cells in each patient sample (1,519,689 malignant cells; 234 to 290,365 per sample), grouped by residual cancer burden (RCB 0-3) and ordered by GLP1R+ percentage within each group. Tracks below the bars show timepoint (Pre/Post), GLP-1 receptor agonist exposure, RCB and drug label (GLP1, DPP4i, not exposed). Numbers next to the track names are Kruskal-Wallis P values for malignant GLP1R+ fraction across the levels of each track (exploratory, not adjusted for multiple testing): RCB P = 0.007, Pre/Post P = 0.088, exposure P = 0.84, drug label P = 0.97. RCB is a patient-level outcome, so Pre and Post samples of the same patient share it; all six RCB 0 samples are pre-treatment. An interactive version with sorting, grouping and filtering is provided as panel_F/interactive.html.

### Step 3: Figure 4, niches, interfaces and differential expression (`scripts/figures/paper_v4/fig_04/run_fig_04_all.R`)

- Purpose: (a) proportion of each of the five niches per core, Pre and Post, by exposure; (b) representative fields of view coloured by niche; (c) cell-type composition of single-niche cells and the niche pairs at niche boundaries; (d) lollipop plots of the top differentially expressed genes, exposed vs not exposed, in malignant cells and macrophages, with Hallmark enrichment.
- Input: niche statistics, niche interfaces, differential-expression tables, field-of-view queries; panel b reads the plot cache `results/figures/paper_v4/fig_04/panel_B/cache/panel_b_plots.qs` (`FIG04_SPATIAL_CACHE`).
- Output: `results/figures/paper_v4/fig_04/` (`FIG04_OUTPUT_ROOT`).
- Key parameters: brackets in panel a mark BH-adjusted q < 0.05; panel d shows up to 8 genes per side with adjusted P < 0.05, ranked by |log2 fold change| within each top-30 list; dot size = % of cells expressing the gene in the up-regulated group; colour = -log10 adjusted P, capped at 300.
- Run: `Rscript scripts/figures/paper_v4/fig_04/run_fig_04_all.R` (about 40 s). `FORCE_SPATIAL=1` redraws panel b from the per-core Seurat objects (about 12 min). The cache stores ggplot objects, so redraw it after changing the ggplot2 version.

#### Figure

**Figure 4. GLP-1 receptor agonist exposure is associated with a macrophage/fibroblast-rich tumour microenvironment before treatment and with distinct malignant and macrophage transcriptional programs.**

![Figure 4a](figures/fig_04/panel_A.png)

**a**, Proportion of cells assigned to each cellular niche in each tumour core from GLP-1-exposed and not-exposed patients, before (Pre; top) and after (Post; bottom) treatment. Each dot is one core (Pre: 5 Not-Exposed, 8 Exposed; Post: 6 Not-Exposed, 11 Exposed). Brackets mark niche-versus-niche differences within an exposure arm (paired Wilcoxon signed-rank test on cores with all five niches, Benjamini–Hochberg (BH) adjusted; * q < 0.05). In Pre Exposed cores, the macrophage/fibroblast niche exceeded the epithelial, malignancy and malignancy-high niches (q = 0.048; Friedman p = 5.2 × 10⁻⁴). No within-arm comparison was significant at Post, and no niche differed between arms after BH correction (Wilcoxon rank-sum test).

![Figure 4b](figures/fig_04/panel_B.png)

**b**, Representative cores and fields of view (FOVs) for each timepoint and exposure arm. Left, whole core (cell centroids coloured by niche) with the selected FOV boxed; right, the FOV with cell segmentation coloured by niche and by cell type. Frames: red, Exposed; blue, Not-Exposed. Exposed exemplars were chosen from cores rich in the macrophage/fibroblast niche and Not-Exposed exemplars for contrast (criteria in Methods). FOVs: Pre Exposed, Core_26738_slide6 FOV 297; Pre Not-Exposed, Core_S21_26881_slide11 FOV 172; Post Exposed, Core_S21_29006C3_slide10 FOV 62; Post Not-Exposed, Core_S24_07116D9_slide8 FOV 233.

![Figure 4c](figures/fig_04/panel_C.png)

**c**, Each cell was assigned to the smallest set of niches covering ≥ 85% of its 10 nearest neighbours. Left, niche composition of cells with a single-niche neighbourhood, pooled per arm and timepoint and scaled to 100% (segments ≥ 5% labelled). Right, fraction of all cells in each arm whose neighbourhood spans two niches (interface A ↔ B); values are printed in the tiles, and rows are ordered by mean fraction. Descriptive; no test was applied.

![Figure 4d](figures/fig_04/panel_D.png)

**d**, Cell-level differential expression between Exposed and Not-Exposed cells for malignant cells (top) and macrophages (bottom), before (left) and after (right) treatment (Malignancy Pre, 92,999 vs 32,037 cells; Post, 863,655 vs 530,998; Macrophage Pre, 90,960 vs 42,044; Post, 444,035 vs 217,416). Lollipops show the 8 genes per direction with the largest |log₂ fold change| (Exposed/Not-Exposed) among genes with adjusted P < 0.05 (Wilcoxon rank-sum test, BH; haemoglobin genes excluded); dot size, percentage of cells expressing the gene in the up-regulated group; dot fill, −log₁₀ adjusted P (capped at 300). Bars show MSigDB Hallmark terms (Enrichr) enriched among the top 30 genes per direction ranked by |log₂ fold change|: Not-Exposed-up terms extend left and Exposed-up terms right; bar length, number of overlapping genes; fill, Enrichr Combined Score (blue, Pre; orange, Post). Terms with adjusted P ≤ 0.05 are shown (up to 12 per direction). Because of the large cell numbers, cell-level P values are very small, so effect sizes are the main read-out.

Boxplots show the median and interquartile range (IQR), with whiskers extending to 1.5 × IQR.

### Step 4: Figure 5, GLP1R+ cells (`scripts/figures/paper_v4/fig_05/run_fig_05_all.R`)

- Purpose: (a) fields of view with the highest and lowest GLP1R+ fractions per timepoint and exposure; (b) composition of GLP1R+ and GLP1R- cells by cell type and niche; (c) GLP1R+ percentage per sample with group contrasts; (d) GLP1R+ percentage in all cells vs malignant cells within each sample; (e) enrichment of GLP1R+ cells by cell type and niche, for the cohort and per group.
- Input: GLP1R+ tables. The runner stops with a list of missing files unless these exist under `results/GLP1R/`: `panel_F/tables/composition_celltype.csv`, `panel_F/tables/composition_niche.csv`, `panel_G/tables/association_stats.csv`, `tables/unit_level_metrics.csv`, `progression/fig1_overall/tables/unit_values.csv`, `progression/fig1_overall/tables/contrasts.csv`, `progression/fig2_celltype_niche/tables/tile_stats.csv`. Panel a reads `results/figures/paper_v4/fig_05/panel_A/cache/panel_a_plots.qs` (`FIG05_SPATIAL_CACHE`).
- Output: `results/figures/paper_v4/fig_05/` (`FIG05_OUTPUT_ROOT`).
- Key parameters: panel c marks nominal GLMM P < 0.05; odds ratios, P and BH q are in `panel_C/tables/group_contrasts.csv`.
- Run: `Rscript scripts/figures/paper_v4/fig_05/run_fig_05_all.R` (about 35 s; `FORCE_SPATIAL=1` redraws panel a, about 12 min).

#### Figure

**Figure 5. GLP1R⁺ cells are consistently enriched in malignant cells and malignant niches.**

![Figure 5a](figures/fig_05/panel_A.png)

**a**, Representative fields of view (FOVs) for each timepoint (Pre, left; Post, right) and exposure arm (Exposed, top; Not-Exposed, bottom). For each row: whole core (cell centroids coloured by niche) with the FOV boxed, followed by the FOV with cell segmentation coloured by cell type, by niche, and by niche in greyscale with GLP1R⁺ cells in dark yellow. Exposed FOVs (red frames) were taken from the core and FOV with the highest, and Not-Exposed FOVs (blue frames) from those with the lowest, GLP1R⁺ fraction among malignant and malignancy-adjacent epithelial cells in their group; the images therefore illustrate the spatial pattern and do not represent an exposure effect (see c). FOVs: Pre Exposed, Core_20402_slide4 FOV 24; Pre Not-Exposed, Core_S21_26881_slide11 FOV 149; Post Exposed, Core_S21_29006C3_slide10 FOV 381; Post Not-Exposed, Core_06717_A1_slide3 FOV 263.

![Figure 5b](figures/fig_05/panel_B.png)

**b**, Cell-type (left) and niche (right) composition of GLP1R⁻ and GLP1R⁺ cells across the cohort (mean of per-sample proportions, n = 27 samples); bands connect the same category between the two bars. Segments ≥ 4% are labelled.

![Figure 5c](figures/fig_05/panel_C.png)

**c**, GLP1R⁺ cells as a percentage of all cells per sample, by timepoint and exposure (Pre: 4 Not-Exposed, 8 Exposed; Post: 5 Not-Exposed, 10 Exposed). Brackets show binomial generalized linear mixed-model contrasts: Exposed vs Not-Exposed at Pre (odds ratio (OR) 0.86, p = 0.49) and at Post (OR 0.79, p = 0.30); Post vs Pre in Not-Exposed (OR 1.00, p = 0.88) and in Exposed (OR 0.67, 95% CI 0.49–0.93, p = 0.017; Benjamini–Hochberg (BH) q = 0.061). * nominal p < 0.05; n.s., not significant. Dashed line, cohort median (5.3%).

![Figure 5d](figures/fig_05/panel_D.png)

**d**, GLP1R⁺ percentage among all cells and among malignant cells in each sample; lines join the same sample. The GLP1R⁺ percentage was higher in malignant cells than in the sample overall in 26 of 27 samples (median difference 1.1 percentage points; paired Wilcoxon signed-rank test, p = 9.3 × 10⁻⁶).

![Figure 5e](figures/fig_05/panel_E.png)

**e**, Left, log₂ enrichment of GLP1R⁺ cells in each cell type and niche relative to the overall GLP1R⁺ rate of the same sample (median and IQR across samples; categories with ≥ 20 cells in a sample). Gold, enriched; blue, depleted (one-sample Wilcoxon signed-rank test vs 0, BH q < 0.05 across 21 categories); grey, q ≥ 0.05. Right, median log₂ enrichment within each timepoint and exposure group (colour scale clipped at ±1.2); * q < 0.05, ** q < 0.01, *** q < 0.001 (binomial mixed model per tile, BH-adjusted across all 189 tiles); grey tiles, fewer than 3 samples.

GLP1R⁺ cells were called per cell as described in Methods; samples are patient-timepoint units (27 samples from 21 patients). Boxplots show the median and interquartile range (IQR), with whiskers extending to 1.5 × IQR. In c and d, points are samples (red, Exposed; blue, Not-Exposed); in d, circles mark Pre and triangles Post samples.

### Step 5: Supplementary Figures 4-5, niche definition and interface maps (`scripts/figures/paper_v4/fig_4-5_supp/run_fig_45_supp_all.R`)

- Purpose: (a) k-means distortion for 2-10 niches, with the chosen n = 5; (b) cell-type composition of each niche by arm and timepoint; (c-f) maps of niche combinations (up to three niches) by exposure and timepoint.
- Input: niche-number elbow, niche composition, the SPACEc interface-map pickles `cn_interface_cmap_GLP1_{Exposed,Not_Exposed}.pkl` under `results/figures/cn_interface_niche/{pre,post}/reproduce_plot/`.
- Output: `results/figures/paper_v4/fig_4-5_supp/` (`FIG45_SUPP_OUTPUT_ROOT`); the maps are re-rendered into `panel_{C..F}/render/map.png`, with a shared key in `panel_C/key_c-f.{pdf,png}`.
- Key parameters: k = 20 nearest neighbours; the top 30 combinations by pooled frequency are drawn; node area = frequency x 10,000 pt²; * marks the 20 most frequent combinations.
- Run: `SPACEC_PYTHON=/path/to/spacec/python Rscript scripts/figures/paper_v4/fig_4-5_supp/run_fig_45_supp_all.R` (about 30 s). The maps are drawn by `scripts/figures/paper_v4/fig_4-5_supp/render_cn_interface_maps.py` with `scripts/figures/cn_interface_cmap_plot.py`.

#### Figure

**Supplementary Figure 4-5. Choice of niche number, cell-type make-up of the five cellular niches and niche-combination maps by exposure and timepoint.**

![Supplementary Figure 4-5a](figures/fig_4-5_supp/panel_A.png)

**a**, Elbow plot used to choose the number of cellular niches. Cellular neighbourhoods were built from the cell-type composition of each cell's k = 20 nearest spatial neighbours (SPACEc) and clustered by k-means for n = 2-10 niches; y axis, k-means distortion (sum of squared distances to the cluster centres, x 10^8). n = 5 (dashed line, red point) was chosen.

![Supplementary Figure 4-5b](figures/fig_4-5_supp/panel_B.png)

**b**, Cell-type composition of each niche, from good-quality cells pooled per exposure arm (rows: Exposed, Not-Exposed) and timepoint (columns: Pre, Post), with GLP1R+ and GLP1R- cells combined. Bars are scaled to 100%; the number above each bar is the number of cells in that niche (thousands). Total cells: Exposed Pre 424,673; Exposed Post 2,763,612; Not-Exposed Pre 279,945; Not-Exposed Post 1,331,780 (Pre: 8 Exposed, 5 Not-Exposed cores; Post: 11 Exposed, 6 Not-Exposed cores). Descriptive; no test was applied.

![Supplementary Figure 4-5c](figures/fig_4-5_supp/panel_C.png)

![Supplementary Figure 4-5d](figures/fig_4-5_supp/panel_D.png)

![Supplementary Figure 4-5e](figures/fig_4-5_supp/panel_E.png)

![Supplementary Figure 4-5f](figures/fig_4-5_supp/panel_F.png)

**c-f**, Niche-combination (interface) maps for Exposed Pre (c), Not-Exposed Pre (d), Exposed Post (e) and Not-Exposed Post (f). Each cell was assigned to the smallest set of niches covering >= 85% of its 10 nearest neighbours (one, two or three niches). Each stack of coloured squares is one niche combination (rows: single niches, two-niche and three-niche combinations), and the black dot below it shows the fraction of all good-quality cells in that arm and timepoint assigned to that combination (dot area proportional to frequency; one scale for c-f, key below). Grey lines join each combination to the combinations that contain it plus one more niche. The 30 most frequent combinations of up to three niches are drawn; * marks the 20 most frequent. Cells pooled per arm and timepoint; descriptive.

![Supplementary Figure 4-5c-f key](figures/fig_4-5_supp/key_c-f.png)

The plasmablast niche is labelled Plasmoblast, the spelling of the upstream label.

### Step 6: Supplementary spatial maps (`scripts/figures/paper_v4/fig_supp/run_fig_supp_all.R`)

- Purpose: two pages with one tile per patient sample (cores of two-core samples side by side), grouped by exposure and timepoint: tissue maps coloured by cell type (page 1) and by `nCount_RNA` (page 2).
- Input: `cellmetadata__base.parquet` (good-quality cells with `Inst_Celltype`), QC table (all segmented cells).
- Output: `results/figures/paper_v4/fig_supp/` (`FIG_SUPP_OUTPUT_ROOT`): `figure_page_1` and `figure_page_2` (`.pdf`, `.png`), `panel_A/`, `panel_B/`.
- Key parameters: log10 `nCount_RNA` on one shared viridis scale between the cohort 1st and 99th percentiles, values outside squished; 1:1 coordinates; point size adapts to cell density.
- Run: `Rscript scripts/figures/paper_v4/fig_supp/run_fig_supp_all.R` (about 1 min).

#### Figure

**Supplementary Figure (spatial maps). Tissue maps of the 27 patient samples coloured by cell type and by transcripts per cell.**

Both pages show one tile per patient sample (Patient_Sample_Unified: one patient at one timepoint; 30 CosMx cores). Samples are grouped by GLP-1 receptor agonist exposure and timepoint (Not-Exposed Pre, 4; Not-Exposed Post, 5; Exposed Pre, 8; Exposed Post, 10) in the order of Supplementary Fig. 3. Each point is one cell at its segmentation centroid. Coordinates are kept 1:1 within a tile, but every tile is scaled to fit its box, so tile sizes do not reflect tissue size. Three patient samples have two cores (patient_12__Pre, patient_12__Post, patient_16__Post); the two cores are drawn side by side in one tile.

![Supplementary spatial maps a](figures/fig_supp/panel_A.png)

**a**, Cell type (InSituType) of the 4,800,010 good-quality cells.

![Supplementary spatial maps b](figures/fig_supp/panel_B.png)

**b**, Total transcripts per cell (nCount_RNA) of all 5,187,050 segmented cells, including the 387,040 cells removed by quality control (nCount_RNA < 60 or nFeature_RNA < 30). The colour scale is log10 and shared by all tiles, running from the cohort 1st to 99th percentile (9 to 5,876 transcripts); values outside this range take the end colour.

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
