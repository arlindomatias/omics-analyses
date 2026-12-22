# From raw reads to a gene count table (GSE295281)

Hippocampus of female C57BL/6J mice, one month after AC-T chemotherapy (n = 5) or saline (n = 6).
AC-T is doxorubicin + cyclophosphamide, then paclitaxel. Reads are paired-end, NextSeq 2000.
Differential expression is done in [`../bulk_rna_seq_tximport`](../bulk_rna_seq_tximport).

**Report:** [SRA to count table](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/raw_reads_processing/reports/report.html)

## Pipeline

Scripts are in [`../../scripts/raw/`](../../scripts/raw).

| Rule | Tool or script | Main outputs |
|---|---|---|
| `download_sra` | curl, `vdb-validate` | `.sra` files from the NCBI mirror on AWS |
| `fasterq_dump` | sra-tools | Temporary FASTQ |
| `download_transcriptome`, `salmon_index` | curl, Salmon | GENCODE M35 index, k = 31, no decoys |
| `fastqc`, `multiqc` | FastQC, MultiQC | `reports/multiqc_report.html` |
| `salmon_quant` | Salmon `-l A --gcBias --seqBias` | Transcript quantification |
| `check_mapping_rate` | Python | Stops below `min_mapping_rate`, 30% |
| `tx2gene`, `qc_summary` | `tx2gene.py`, `qc_summary.py` | `data/tx2gene.tsv`, `results/qc_summary.tsv` |
| `tximport` | `tximport.R` | `data/txi_gene.rds`, `results/*_gene*.tsv` |
| `qc_plots`, `session_info`, `report` | `qc_plots.py`, `report.py` | QC figures, `reports/report.html` |

## Notes

- All samples mapped at about 92%.
- Reads are not trimmed: Salmon uses selective alignment, and base quality stays high except at the last cycle of read 2.
- The index has no genome decoys, because a decoy-aware index does not fit in 15 GB of RAM.
- For DESeq2 use `data/txi_gene.rds`, not rounded `results/counts_gene.tsv`: those counts are estimates.
- SRR33247678 (saline) is probably an XO female: almost no *Xist*, and no *Ddx3y* or *Eif2s3y*. It is processed here
  and excluded from the DE analysis.

## Running

Large files go to `$DATA/GSE295281/`. FASTQ files go to `fastq_scratch`, set in `config.yaml`, and are deleted after use.
Allow about 25 GB of fast scratch space per sample running at the same time.

```bash
export DATA=/path/to/large/storage
snakemake -n --use-conda             # dry-run
snakemake --use-conda --cores 8 --resources download=3 scratch_dump=1
```

## Data

GEO [GSE295281](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE295281), BioProject PRJNA1254109, PMID 41519984.
Please cite the original authors.
