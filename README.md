# Analysis code for "LYVE1⁺ macrophage" PhD thesis

This repository contains the analysis code behind the PhD thesis on LYVE1⁺
macrophage biology. It covers four analyses: bulk RNA-seq of sorted
macrophage populations, an in-vitro single-cell RNA-seq differentiation
timecourse, a human heart single-cell/single-nucleus macrophage atlas, and a
four-donor PBMC study of donor-to-donor variability.

## Repository layout (three parts)

| Folder | Thesis chapters | Content |
|---|---|---|
| `bulk-rnaseq/` | Ch. 2, Ch. 3 | qRT-PCR figure (`qpcr/`); bulk RNA-seq DESeq2, TF activity, deconvolution; bulk preprocessing (`upstream/`) |
| `single-cell/` | Ch. 4, Ch. 6.2.3 | MDI vs MDIX differentiation timecourse (`timecourse/`); four-donor variability (`donor-variability/`); 10x quantification and velocyto (`upstream/`) |
| `atlas/` | Ch. 5 | Human heart sc/sn macrophage atlas |
| `env/` | — | Environment specifications |

Each part has its own `README.md` listing the scripts in run order, what each
does, its inputs and outputs; under `single-cell/` those lists are in the two
study READMEs (`timecourse/`, `donor-variability/`) that it points to.

## Nomenclature (important)

Certain components of the differentiation cocktail and the antagonists used
against them are referred to by placeholder names throughout this repository
for intellectual-property reasons. Numeric concentrations are retained.

## Known reproducibility limitation

The analyses were run across several machines and conda environments over
2024–2026: notebooks record Python 3.10–3.12 kernels and both scvi-tools 1.2.0
and 1.3.0 (see `env/`). `env/environment.yml` records a single workable
environment with the only versions that are recorded in the sources pinned;
exact per-notebook environments were not captured at run time.

## Setup

Python side:

```bash
conda env create -f env/environment.yml
conda activate lyve1-thesis
```

R side: packages are listed (without invented versions) in
`env/sessionInfo.txt`; install with `BiocManager::install(...)` /
`install.packages(...)`. renv was never used for this project.

## Paths

The scripts carry the absolute paths of the machines they ran on
(`/home/yanjun2`, `/home/yanjun3`, `/Users/yanjun`, `/home/yc`) and must be
edited before they are re-run. They are left as written on purpose: they are
the record of what was run.

## Data availability

**Raw and intermediate data are NOT part of this repository.** All scripts
read inputs from such absolute paths (see [Paths](#paths)). The Chapter 5 heart
atlas is built on public data from the DISCO database. A public data deposit
of the remaining data is planned:

> Data DOI (Zenodo): **[to be added]**

**Before any dataset is deposited alongside this code, the identifier mapping
held outside this repository must be applied to the data — the code in this
repository assumes the renamed labels and will not run against the original
data files.**

## Run order (summary)

1. `bulk-rnaseq/upstream/` — bulk alignment and quantification; `single-cell/upstream/` —
   10x quantification and spliced/unspliced looms.
2. `bulk-rnaseq/qpcr/fig2_5_1_qpcr.R` — qPCR figure.
3. `bulk-rnaseq/01_deseq2_analysis.R` then `02_decoupler_tf_activity.R` (same R session);
   `03_momacverse_projection.R`, `04_music_deconvolution.R`, `05_celldistinguisher_deconvolution.R`
   and `helpers/plotpca.R` are standalone follow-ups.
4. `single-cell/timecourse/` — hashtag demultiplexing (`00`, `00b`; R/Seurat), per-day
   QC/clustering (01–05), integration benchmark (06), cell-count figure (07), SCENIC regulon
   figures (08), temporal GSEA (09), Slingshot/Monocle3 pseudotime (10, 11),
   then the `momac/` analysis chain and figure notebooks.
5. `atlas/` — atlas integration chain (`atlas/integration/`, `atlas/sn/`), annotation, scoring,
   and R plotting scripts.
6. `single-cell/donor-variability/` — Seurat merge/QC/annotation of the four-donor PBMC pool
   and the CellTypist QC notebook.

Details, inputs and outputs per script are in the READMEs of the three parts.

## Thesis figure → script index

Only figures whose producing script is established in the chapter READMEs
are listed.

| Thesis figure | Script |
|---|---|
| Fig 2.4b (flow t-SNE) | Removed from the thesis |
| Fig 2.5.1 (qRT-PCR) | `bulk-rnaseq/qpcr/fig2_5_1_qpcr.R` |
| Figs 4.4.1–4.4.3 | No producing script identified |
| Fig 4.4.4 (cell numbers) | `single-cell/timecourse/07_cell_counts.py` |
| Figs 4.4.5–4.4.8 | `single-cell/timecourse/momac/fig4_4_5_to_8_umaps_dotplots.ipynb` |
| Figs 4.4.9–4.4.11 | `single-cell/timecourse/momac/fig4_4_9_to_11_marker_module_heatmaps.ipynb` |
| Fig 4.4.12 (forward projection) | `AddModuleScore(l1pos/l1neg)` block in `single-cell/timecourse/00_demultiplex_htodemux_full.R` |
| Fig 4.4.13 (MoMacVerse projection) | `bulk-rnaseq/03_momacverse_projection.R` |
| Fig 4.4.14 (Mac4 GO) | `single-cell/timecourse/momac/fig4_4_14_mac4_go_enrichment.ipynb` |
| Fig 4.4.15 (cluster proportions) | `single-cell/timecourse/momac/fig4_4_15_cluster_proportions.ipynb` |
| Fig 4.4.16 (spliced/unspliced QC) | `single-cell/timecourse/momac/Figure_velo_cellrank.ipynb` |
| Figs 4.4.17–4.4.19 | `single-cell/timecourse/momac/fig4_4_17_to_19_velocity_trajectory.ipynb` |
| Fig 4.4.20 (pseudotime, 3 methods) | `single-cell/timecourse/10_slingshot_pseudotime.R`, `single-cell/timecourse/11_monocle3_pseudotime.R`, Palantir in `single-cell/timecourse/momac/uncorrected_new.ipynb` |
| Figs 4.5.1–4.5.3 (SCENIC MAF) | `single-cell/timecourse/08_scenic_regulons.ipynb` (twin: `atlas/scenic_heart.ipynb`) |
| Chapter 5 figures | Per-figure script mapping not established |
| Chapter 6.2.3 / Suppl. S7.x | `single-cell/donor-variability/` (folder-level) |

## Exploratory analyses (attempted, not reported in the thesis)

The following analyses were attempted during the project but did not produce
results robust enough to report, and they are not described in the thesis.
The code is included so that the work done can be inspected.

- In silico transcription-factor perturbation (CellOracle) —
  `single-cell/timecourse/exploratory/celloracle_pax8_exploratory.ipynb`
- Fate mapping (CellRank) —
  `single-cell/timecourse/momac/Figure_velo_cellrank.ipynb`
- Cell–cell interaction analysis (LIANA) —
  `atlas/exploratory/heart_sn_liana.ipynb`

## License

License to be confirmed pending IP review.
