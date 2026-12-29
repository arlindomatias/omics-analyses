# Omics analyses: effects of chemotherapy on the brain, the blood and the peripheral nerves

Reproducible analyses of public datasets on the side effects of chemotherapy.
Most are about chemotherapy-induced cognitive impairment ("chemobrain") in mice and rats.

## Structure

| Folder | Data type | Projects |
|---|---|---|
| [`bulk-rna-seq/`](bulk-rna-seq) | Bulk RNA-seq (and pseudobulk) | GSE295281 from raw reads; GSE178812, GSE216146, GSE236404, GSE267844 and GSE325554 from GEO; meta-analysis of the six datasets |
| [`proteomics/`](proteomics) | Label-free proteomics | Hippocampus, AC-T chemotherapy vs sham (PXD017271) |
| [`micro-rna-seq/`](micro-rna-seq) | Small RNA-seq | GSE260661: plasma of patients on FOLFOX, peripheral neuropathy |
| [`microarray/`](microarray) | Two-colour microarray | GSE27422: blood leukocytes after cyclophosphamide |
| [`spatial-transcriptomics/`](spatial-transcriptomics) | 10x Visium | GSE325554: brain sections, paclitaxel vs vehicle |
| [`single-cell-rna-seq/`](single-cell-rna-seq) | 10x single-cell RNA-seq | GSE216146: hippocampus, cisplatin vs control (notebooks) |
| [`scripts/`](scripts) | | Code shared by the projects, by role |

The meta-analysis uses only the bulk and pseudobulk projects.

Each project has `data/`, `results/`, `plots/`, `envs/`, `reports/`, a `Snakefile` and a `config.yaml`.
The single-cell project is the exception: self-contained notebooks, with no pipeline.
Shared environments are in [`scripts/envs/`](scripts/envs): `report` for every pipeline, `bulk-de` for the R analyses of the bulk, microarray, miRNA and proteomics projects.

## Reports

| Project | Report |
|---|---|
| Bulk: raw reads, GSE295281 | [SRA to count table](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/raw_reads_processing/reports/report.html) |
| Bulk: differential expression and enrichment | [GSE295281](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/bulk_rna_seq_tximport/reports/report.html), [GSE178812](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/analysis_from_geo_data/GSE178812/reports/report.html), [GSE216146](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/analysis_from_geo_data/GSE216146/reports/report.html), [GSE236404](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/analysis_from_geo_data/GSE236404/reports/report.html), [GSE267844](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/analysis_from_geo_data/GSE267844/reports/report.html), [GSE325554](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/analysis_from_geo_data/GSE325554/reports/report.html) |
| Bulk: meta-analysis | [Chemotherapy effects across datasets](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/meta_analysis/reports/report.html) |
| Proteomics | [Hippocampal proteome, ACT vs sham](https://arlindomatias.github.io/omics-analyses/proteomics/reports/report.html) |
| MicroRNA: GSE260661 | [Plasma microRNAs and neuropathy](https://arlindomatias.github.io/omics-analyses/micro-rna-seq/GSE260661/reports/report.html) |
| Microarray: GSE27422 | [Leukocytes after cyclophosphamide](https://arlindomatias.github.io/omics-analyses/microarray/GSE27422/reports/report.html) |
| Spatial: GSE325554 | [Spatial transcriptomics of the mouse brain](https://arlindomatias.github.io/omics-analyses/spatial-transcriptomics/GSE325554/reports/report.html) |
| Single-cell: GSE216146 | [Cisplatin chemobrain at single-cell resolution](https://arlindomatias.github.io/omics-analyses/single-cell-rna-seq/single_cell_notebook/reports/report.html) |

## Running

Requires Linux (x86-64), conda and Snakemake 9. Datasets and methods are in the README of each folder.

```bash
git clone https://github.com/arlindomatias/omics-analyses.git
cd omics-analyses/<folder>/<project>
export DATA=/path/to/large/storage     # raw data live outside the repository
snakemake -n --use-conda               # dry-run
snakemake --use-conda --cores 2
```

## Audits

Reviewed with [multiagent-audit](https://github.com/arlindomatias/multiagent-audit):
[bulk RNA-seq](https://github.com/arlindomatias/multiagent-audit/blob/main/audits/omics-analyses/bulk-rna-seq/2026-12-14/README.md) and [proteomics](https://github.com/arlindomatias/multiagent-audit/blob/main/audits/omics-analyses/proteomics/2026-12-18/README.md).

## Data and license

All datasets are public; please cite their original authors.
Code and analysis outputs: [MIT](LICENSE) © 2026 Arlindo César Matias Pereira.
