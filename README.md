# Human LYVE-1⁺ macrophages in culture and in the heart

**How closely can a macrophage grown from a blood monocyte resemble one that lives in human tissue?**

In my PhD research, I used LYVE-1 as a starting point for studying macrophage identity. A cell can express this marker without sharing the wider transcriptional programme of a tissue macrophage. I therefore followed the cells as they differentiated, compared their gene expression with tissue references and asked which macrophage populations in the human heart they most closely resembled.

[Experimental design](#experimental-design) · [Explore the analyses](#explore-the-analyses) · [Figure index](#figure-index) · [Reproducibility](#reproducibility)

## Experimental design

![Parallel experiments with human blood monocytes. Single-cell RNA-seq sampled MDI and MDIX daily from day 1 through day 5. The marker panel compared day 0 and day 5. A separate bulk experiment compared three macrophage groups on day 7.](design/study.svg)

MDI is the reference differentiation condition. MDIX adds a component referred to here as **X**. The time course asks when these conditions diverge. A separate endpoint experiment asks which genes distinguish the resulting macrophage populations.

### 1. What changes beyond LYVE-1?

I measured surface LYVE-1 by flow cytometry and examined **LYVE1, F13A1 and MRC1** by RT-qPCR. The marker panel compares starting monocytes with day 5 cells under both conditions. The RNA-seq experiment broadened the comparison to the transcriptome.

For bulk RNA-seq, I compared cultured LYVE-1⁺ macrophages with LYVE-1⁻ and inflammatory M1-like macrophages. Sorted LYVE-1⁺ macrophages from human umbilical cord provided a tissue reference. The main DESeq2 script focuses on the cultured groups and excludes the cord samples from that contrast. Pathway analysis highlighted endocytosis, phagocytosis and lysosomal function.

### 2. When do the cells diverge?

An endpoint average can change because individual cells change their expression or because the culture contains a different mix of cells. To distinguish these possibilities, I sampled MDI and MDIX cultures daily for five days. At each time point, I labelled the two conditions with separate hashtags and pooled them for single-cell RNA sequencing.

I compared cell-state frequencies over time, reconstructed trajectories and used SCENIC to infer transcription factor activity. Both cultures contained related states. Under MDIX, a larger share of cells followed the LYVE-1⁺ programme, with sustained inferred MAF activity later in the time course. These trajectories describe populations sampled on successive days. Tracking individual cells would require lineage tracing.

### 3. Which cardiac macrophages share that programme?

I built parallel human heart references from single-cell and single-nucleus RNA-seq. Keeping the two modalities separate let me examine which populations each recovered. To compare culture with tissue, I scored culture-derived gene signatures in the heart atlas and projected cardiac signatures back into the cultured cells. This preserved differences between the two settings that joint integration could obscure.

**The closest transcriptional match was an adult NRP1⁺, perivascular-like cardiac macrophage population.** The comparison narrows the scope of the model. Gene expression alone cannot establish where those cells sit in tissue or whether their functions are equivalent.

### 4. Why does yield vary across donors?

In a separate exploratory analysis, I compared peripheral blood mononuclear cells (PBMCs) from four donors selected for higher or lower LYVE-1⁺ macrophage yield. I examined immune-cell composition and monocyte expression by donor. With two donors per group, this analysis generates hypotheses for a larger study.

## Explore the analyses

Each link opens a guide to the relevant inputs, methods and scripts. The original directory names preserve links from the thesis.

| Analysis | What you can inspect |
| --- | --- |
| [Marker expression](01-chapter2-flow-qpcr/) | Donor-paired RT-qPCR plots for three markers. Flow cytometry was analysed separately. |
| [Bulk transcriptomics](02-chapter3-bulk-rnaseq/) | DESeq2 contrasts, pathway enrichment, transcription factor activity and comparisons with MoMacVerse |
| [Single-cell differentiation](03-chapter4-scrna-timecourse/) | Hashtag demultiplexing, daily QC, integration, state proportions, trajectories and regulons |
| [Human heart atlas](04-chapter5-heart-atlas/) | Parallel scRNA-seq and snRNA-seq references, annotation, signature scoring and tissue metadata |
| [Donor variability](05-chapter6-donor-variability/) | PBMC composition, monocyte subsets and donor-level aggregation |
| [Read processing](00-upstream/) | Reconstructed alignment, quantification and velocity input workflows |

## Figure index

<details>
<summary>Find the analysis behind a thesis figure</summary>

| Figure | Analysis |
| --- | --- |
| 2.5.1 | [RT-qPCR marker panel](01-chapter2-flow-qpcr/fig2_5_1_qpcr.R) |
| 4.4.4 | [Cell counts](03-chapter4-scrna-timecourse/07_cell_counts.py) |
| 4.4.5–8 | [Cell states, markers and condition densities](03-chapter4-scrna-timecourse/momac/fig4_4_5_to_8_umaps_dotplots.ipynb) |
| 4.4.9–11 | [Marker and functional module heatmaps](03-chapter4-scrna-timecourse/momac/fig4_4_9_to_11_marker_module_heatmaps.ipynb) |
| 4.4.12–13 | [Bulk signatures in single cells](03-chapter4-scrna-timecourse/00_demultiplex_htodemux_full.R) and [MoMacVerse projection](02-chapter3-bulk-rnaseq/03_momacverse_projection.R) |
| 4.4.14–15 | [Enrichment](03-chapter4-scrna-timecourse/momac/fig4_4_14_mac4_go_enrichment.ipynb) and [state proportions](03-chapter4-scrna-timecourse/momac/fig4_4_15_cluster_proportions.ipynb) |
| 4.4.16–19 | [Splicing QC](03-chapter4-scrna-timecourse/momac/Figure_velo_cellrank.ipynb) and [RNA velocity](03-chapter4-scrna-timecourse/momac/fig4_4_17_to_19_velocity_trajectory.ipynb) |
| 4.4.20 | [Slingshot](03-chapter4-scrna-timecourse/10_slingshot_pseudotime.R), [Monocle 3](03-chapter4-scrna-timecourse/11_monocle3_pseudotime.R) and [Palantir](03-chapter4-scrna-timecourse/momac/uncorrected_new.ipynb) |
| 4.5.1–3 | [SCENIC regulon analysis](03-chapter4-scrna-timecourse/08_scenic_regulons.ipynb) |
| Heart atlas and donor supplement | [Atlas figure notebooks](04-chapter5-heart-atlas/) and [donor analyses](05-chapter6-donor-variability/) |

Scripts for figures 4.4.1–3 have not been identified. The heart atlas and donor supplement are indexed at folder level. CellOracle, CellRank fate mapping and LIANA analyses in this repository were exploratory.

</details>

## Reproducibility

This repository contains analysis code. Raw sequencing files and intermediate matrices are held separately. The heart references draw on public datasets from [DISCO](https://disco.bii.a-star.edu.sg/v1/). File paths and labels need to match the local inputs. Some experimental components use placeholder names.

<details>
<summary>Software, execution order and version notes</summary>

- **Python.** See [environment.yml](env/environment.yml). The notebooks span Python 3.10–3.12 and scvi-tools 1.2.0 and 1.3.0. The environment file captures recorded versions where available.
- **R.** See the [package list](env/sessionInfo.txt). The bulk [differential expression](02-chapter3-bulk-rnaseq/01_deseq2_analysis.R) and [transcription factor](02-chapter3-bulk-rnaseq/02_decoupler_tf_activity.R) scripts share objects and run in that order in the same R session.
- **Atlas versions.** The [annotation notebook](04-chapter5-heart-atlas/annotation_sc.ipynb) labels Leiden cluster 7 as Mac6. The [figure notebook](04-chapter5-heart-atlas/chapter5_sc.ipynb) groups it with Mac5. The thesis shows six single-cell groups. Check the mapping before combining outputs across versions.
- **Data preparation.** Match identifiers to the labels used by the scripts before reanalysis or data release. The upstream scripts were reconstructed from recorded commands and outputs. Some notebooks depend on interactive session state.

```bash
conda env create -f env/environment.yml
conda activate lyve1-thesis
```

</details>

Licensing is pending institutional review.
