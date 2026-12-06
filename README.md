# The effect of GLP1 Receptor Targeting Agents on Chemoimmunotherapy Effectiveness in Triple-Negative Breast Cancer

Code accompanying the manuscript:

> Bethania Santos<sup>1a</sup>, Maycon Marção<sup>2,3a</sup>, Ishrat Durdana<sup>1</sup>, Felipe Segato Dezem<sup>2,3</sup>, Lavanya Vumma<sup>1</sup>, Hannah Chasteen<sup>2,3</sup>, Brian Lee<sup>1</sup>, Song Zhang<sup>4</sup>, Cheryl Lewis<sup>4</sup>, Yan Peng<sup>5</sup>, Alexis LeVee<sup>6</sup>, Megan Wong<sup>6</sup>, Joanne Mortimer<sup>6</sup>, Philipp E. Scherer<sup>7</sup>, Heather McArthur<sup>1*</sup>, Jasmine T. Plummer<sup>2,3,*</sup>, Joshua Gruber<sup>1*</sup>. **The effect of GLP1 Receptor Targeting Agents on Chemoimmunotherapy Effectiveness in Triple-Negative Breast Cancer**. Manuscript submitted, 2026.
>
> <sup>a</sup>Contributed equally as co-first author. <sup>*</sup>Corresponding author.

This repository contains the code that builds the figures of the manuscript from the processed CosMx spatial single-cell data: one runner per figure, the panel builders it calls, and the shared plotting helpers. It is a curated release; exploratory and development work is not included.

## Repository structure

```
scripts/figures/paper_v3/paper_v3_config.R         paths, cohort filter and output folders shared by all figures
scripts/figures/paper_v3/shared/                   plotting helpers (themes, colours, volcano and enrichment plots)
scripts/figures/paper_v3/fig_03/                   Figure 3 runner, assembler and panel builders
scripts/figures/paper_v3/fig_03_supp/              Supplementary Figure 3 runners, assemblers and panel builders
scripts/figures/paper_v3/fig_05/                   Figure 5 panel builders
scripts/figures/paper_v3/fig_prepost_combined/     Figure 4 panel builders (Pre and Post treatment combined)
scripts/figures/paper_v3/fig_04/shared/            field-of-view plotting used by Figure 4b
scripts/figures/paper_v3/spatial_zoom_run.R        field-of-view figure from a YAML config (Figure 3d)
scripts/figures/paper_v4/fig_03_supp/              Supplementary Figure 3f and its interactive HTML version
scripts/figures/paper_v4/fig_04/, fig_05/          Figure 4 and 5 runners and assemblers
scripts/figures/paper_v4/fig_4-5_supp/             Supplementary Figures 4-5 runner, assembler and interface-map renderer
scripts/figures/paper_v4/fig_supp/                 supplementary spatial maps (cell type and nCount_RNA per patient sample)
scripts/figures/cn_interface_cmap_plot.py          niche-combination map drawing, used by the interface-map renderer
env/R_packages.tsv                                 R version and package versions used
env/spacec_MM.yml                                  conda environment for the Python (SPACEc) step
docs/ANALYSIS_GUIDE.md                             inputs, run order, parameters and figure mapping
```

## Requirements

- R 4.3.1 with the packages and versions listed in `env/R_packages.tsv` (CRAN, Bioconductor and GitHub sources are given per package).
- Python 3 with SPACEc for the interface maps of Supplementary Figures 4-5c-f; the environment is pinned in `env/spacec_MM.yml`.

```bash
conda env create -f env/spacec_MM.yml
export SPACEC_PYTHON="$(conda run -n spacec_MM which python)"
```

## How to run

Run every command from the repository root, with the input files placed as described in [`docs/ANALYSIS_GUIDE.md`](docs/ANALYSIS_GUIDE.md). `BRCA_GLP1_ROOT` (default `.`) is the folder that holds `scripts/`, `metadata/` and `results/`; set it if the data live elsewhere. Each runner writes the composite figure, one folder per panel with the data behind it, and a `QUERY.txt` with the inputs and counts of the build.

| Step | Script | Input | Output | Manuscript item |
|------|--------|-------|--------|-----------------|
| 1 | `scripts/figures/paper_v3/fig_03/run_fig_03_all.R` | sample metadata, patient-sample map, field-of-view image, composition table | `results/figures/paper_v4/fig_03/` | Figure 3 |
| 2 | `scripts/figures/paper_v3/fig_03_supp/run_fig_03_supp_finalized.R` | QC table, replication profiles, UMAP part, composition table | `results/figures/paper_v4/fig_03_supp/` | Supplementary Figure 3 |
| 3 | `scripts/figures/paper_v4/fig_04/run_fig_04_all.R` | niche statistics, interface tables, DE and enrichment tables | `results/figures/paper_v4/fig_04/` | Figure 4 |
| 4 | `scripts/figures/paper_v4/fig_05/run_fig_05_all.R` | GLP1R+ association tables | `results/figures/paper_v4/fig_05/` | Figure 5 |
| 5 | `scripts/figures/paper_v4/fig_4-5_supp/run_fig_45_supp_all.R` | elbow scores, niche composition, interface-map pickles | `results/figures/paper_v4/fig_4-5_supp/` | Supplementary Figures 4-5 |
| 6 | `scripts/figures/paper_v4/fig_supp/run_fig_supp_all.R` | base cell-metadata part, QC table | `results/figures/paper_v4/fig_supp/` | Supplementary spatial maps |

```bash
Rscript scripts/figures/paper_v3/fig_03/run_fig_03_all.R
Rscript scripts/figures/paper_v3/fig_03_supp/run_fig_03_supp_finalized.R
Rscript scripts/figures/paper_v4/fig_04/run_fig_04_all.R
Rscript scripts/figures/paper_v4/fig_05/run_fig_05_all.R
Rscript scripts/figures/paper_v4/fig_4-5_supp/run_fig_45_supp_all.R
Rscript scripts/figures/paper_v4/fig_supp/run_fig_supp_all.R
```

## Data availability

The data generated in this study will be deposited in the NCBI Gene Expression Omnibus (GEO DataSets). The submission is in preparation, and the accession number will be added here as soon as it is available. No raw or processed data are stored in this repository; see [`docs/ANALYSIS_GUIDE.md`](docs/ANALYSIS_GUIDE.md) for where each script expects its input files.

## Citation

If you use this code, please cite the manuscript above.

## License

Released under the MIT license; see [`LICENSE`](LICENSE).

## Contact

Please use GitHub issues for questions about the code.
