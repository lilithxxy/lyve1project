# bulk-rnaseq/upstream — bulk alignment and quantification

Upstream processing that produced the raw inputs for the bulk RNA-seq chapter.
The script here is a **reconstruction**: it was rebuilt from the recorded
commands and pipeline outputs found on this machine, not copied from an
original script file (the draft files in `~/Downloads` referenced by the
author could not be found; nothing was available to copy).

| Script | Role | Evidence |
|---|---|---|
| `00_preprocess_bulk.sh` | Bulk RNA-seq (human, paired-end Novogene): FastQC → Trimmomatic (PE, TruSeq3-PE, ILLUMINACLIP 2:30:7, LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15, MINLEN:36) → STAR paired-end (`--readFilesCommand zcat`, human toplevel FASTA + Ensembl 110 GTF; mouse FASTA unrecorded) → featureCounts (no `-p`) | candidate's recorded paired-end command; GTFs on disk; author's notes |

Differences between this script and the submitted thesis Methods (6.1 / 7.1):
ILLUMINACLIP 2:30:7 vs 2:30:10, toplevel vs primary assembly, and featureCounts
`-p` not recorded for the human bulk.

The single-cell upstream scripts (`cellranger count` and velocyto) are in
`single-cell/upstream/`, with their own `README.md`.
