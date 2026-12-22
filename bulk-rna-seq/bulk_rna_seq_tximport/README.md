# AC-T chemotherapy and the mouse hippocampus (GSE295281)

Differential expression and enrichment from Salmon/tximport counts.
Hippocampus of 12-week-old female C57BL/6J mice, one month after AC-T chemotherapy or saline.
AC-T is doxorubicin + cyclophosphamide, then paclitaxel. The input comes from
[`../raw_reads_processing`](../raw_reads_processing).

**Report:** [Differential expression and enrichment](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/bulk_rna_seq_tximport/reports/report.html)

## Results

18,606 genes tested, 5 AC-T vs 5 saline samples: **489 DEGs**, 194 up and 295 down in AC-T.

- **Tissue composition may explain much of this (AUD-01).** Thalamic markers (*Tcf7l2*, *Shox2*, *Gbx2*, *Prkcd*, *Zic1*)
  are higher in every saline sample. The down DEGs follow them even within the saline group. These data cannot separate
  dissection from treatment-related tissue loss.
- **SRR33247678 (saline) is excluded.** It is probably an XO female: almost no *Xist*, no Y-linked gene, and single-X
  dosage of X-escape genes.
- **Possible batch.** The first digit of the mouse ID may be a cage or processing batch. It is nested within the group,
  so it cannot be a covariate.

## Methods

Rules and settings are in the [shared DE pipeline](../README.md#shared-de-pipeline). Specific to this project:

- Prepare step: `01_prepare_tximport.R`, with `DESeqDataSetFromTximport` and transcript-length offsets.
- Design `~ group`. Genes need at least 10 counts in 5 samples, the smallest group.
- Ensembl IDs without version; Entrez IDs for KEGG, with ties resolved by the largest |stat|.
- `log2FoldChange_shrunk` in `top_table.csv` is the apeglm value; `log2FoldChange` is the MLE.

## Running

```bash
snakemake -n --use-conda               # dry-run
snakemake --use-conda --cores 2
```

For another dataset, copy `config.yaml`, edit the input, condition column and group labels, and add `--configfile other.yaml`.
Labels must be valid R names, such as `ACT`. Use a separate checkout, because outputs go to the same folders.

## Data

GEO [GSE295281](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE295281), PMID 41519984. Please cite the original authors.
