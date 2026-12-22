# Bulk RNA-seq: chemotherapy-induced transcriptional changes in the rodent brain

Snakemake + R workflows for public GEO datasets on chemotherapy-induced cognitive impairment ("chemobrain").
They go from raw reads to differential expression (DE), enrichment and protein networks.

## Projects

| Project | Data | Comparison | Report |
|---|---|---|---|
| [`raw_reads_processing`](raw_reads_processing) | GSE295281, SRA runs | From raw reads to gene counts | [Report](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/raw_reads_processing/reports/report.html) |
| [`bulk_rna_seq_tximport`](bulk_rna_seq_tximport) | GSE295281, counts from the project above | Mouse hippocampus, AC-T vs saline | [Report](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/bulk_rna_seq_tximport/reports/report.html) |
| [`GSE178812`](analysis_from_geo_data/GSE178812) | GEO counts | Mouse hippocampus, doxorubicin vs sham | [Report](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/analysis_from_geo_data/GSE178812/reports/report.html) |
| [`GSE216146`](analysis_from_geo_data/GSE216146) | 10x single-cell counts, summed per sample | Mouse hippocampus, cisplatin vs PBS | [Report](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/analysis_from_geo_data/GSE216146/reports/report.html) |
| [`GSE236404`](analysis_from_geo_data/GSE236404) | GEO normalized counts | Rat dentate gyrus, doxorubicin vs vehicle | [Report](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/analysis_from_geo_data/GSE236404/reports/report.html) |
| [`GSE267844`](analysis_from_geo_data/GSE267844) | GEO FPKM | Rat hippocampus, docetaxel vs saline | [Report](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/analysis_from_geo_data/GSE267844/reports/report.html) |
| [`GSE325554`](analysis_from_geo_data/GSE325554) | Visium counts, summed over the hippocampus | Mouse hippocampus, paclitaxel vs vehicle | [Report](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/analysis_from_geo_data/GSE325554/reports/report.html) |
| [`meta_analysis`](meta_analysis) | Results of the six DE projects | Agreement and pooled effects across datasets | [Report](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/meta_analysis/reports/report.html) |

## Shared DE pipeline

The six DE projects run the scripts in [`../scripts/de/`](../scripts/de).
Each `config.yaml` holds everything specific to the dataset.

| Rule | Script | Main outputs |
|---|---|---|
| `download_*` | curl | Raw GEO files, only while missing; provenance in `data/<GSE>_download.tsv` |
| `prepare` | `01_prepare_<source>.R` | `data/dds_raw.rds` or `data/se_raw.rds`, `data/colData.csv` |
| `differential` | `02_differential_expression_and_qc.R`, or `..._limma.R` | `results/top_table.csv`, `results/de_summary.tsv`, QC and DE plots |
| `kegg_annotation` | curl | `cache/kegg/`, downloaded once; delete it to refresh |
| `enrichment` | `03_enrichment.R` | `results/GSEA_*.csv`, `results/enrichment_STRING_full.csv`, `results/{edges,nodes}_PPI.csv`, pathview maps |
| `sample_qc` | `04_sample_qc.R` | `results/sample_qc.tsv`, `results/marker_tests.tsv` |
| `robustness` | `05_robustness.R` | `results/camera_*.csv`, `results/sensitivity*` |
| `summary_panel` | `06_summary_panel.R` | `plots/summary_panel.png` |
| `celltype_de` | `07_celltype_de.R` | DE per cell type, GSE216146 only |
| `report` | `report.py` | `reports/report.html` |

## Shared methods

- **Filter.** At least 10 counts in *k* samples. GSE267844 uses FPKM ≥ 1.
- **DE.** DESeq2 with `fitType = "local"`. GSE236404 and GSE267844 have no raw counts in GEO, so they use limma-trend.
- **DEGs.** `padj < 0.05` and `|log2FC| > 0.5`, on the apeglm-shrunken log2FC for DESeq2 and the logFC for limma.
  Unadjusted p-values are never used. Positive log2FC means higher in the treated group.
- **GSEA.** GO and KEGG with `clusterProfiler`, ranked by the Wald or moderated t statistic, BH adjustment, fixed seed.
  It treats genes as independent and is at null level in several datasets (AUD-02).
- **Correlation-aware tests.** `limma::camera` on KEGG and GO BP, as a check on GSEA.
- **STRING.** v12.0, combined score ≥ 700, all tested genes as background.
- **Sample composition.** Samples are scored for markers of neighbouring regions and contaminants.
- **Sensitivity.** The DE model is refitted with marker scores, mitochondrial fraction, PCs or cell-type fractions.

## Running

Requires Linux (x86-64), Conda, Snakemake 9 and internet access. Exact package versions are locked in each `envs/`.

```bash
git clone https://github.com/arlindomatias/omics-analyses.git
cd omics-analyses/bulk-rna-seq/<project>
export DATA=/path/to/large/storage   # large raw files live here
snakemake -n --use-conda             # dry-run
snakemake --use-conda --cores 2
```

`*.rds` files are not versioned. On a fresh clone, run `raw_reads_processing` before `bulk_rna_seq_tximport`.
Its command is in the [project README](raw_reads_processing). Run `meta_analysis` last.

## Audit, data and license

"AUD-nn" refers to the [multi-agent audit of 2026-12-14](https://github.com/arlindomatias/multiagent-audit/blob/main/audits/omics-analyses/bulk-rna-seq/2026-12-14/README.md).

All datasets are public on NCBI GEO; please cite their original authors. Code and outputs:
[MIT](../LICENSE) © 2026 Arlindo César Matias Pereira.
