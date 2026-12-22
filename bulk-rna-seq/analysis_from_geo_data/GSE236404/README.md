# Doxorubicin and the rat dentate gyrus (GSE236404)

Differential expression and enrichment from the normalized table deposited in GEO.
Dentate gyrus of 6-month-old male F344 rats, doxorubicin (**DOX**, n = 8) vs vehicle (**VEH**, n = 10).
The doxorubicin + ABT-263 group of the series is not used.

**Report:** [Differential expression and enrichment](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/analysis_from_geo_data/GSE236404/reports/report.html)

## Results

- **No DEGs** among 14,568 genes; the smallest padj is 0.16. The PCA does not separate the groups.
  294 genes have p < 0.01, against about 146 expected by chance.
- **GSEA is descriptive only.** It gives 328 GO terms and 29 KEGG pathways: ribosome and oxidative phosphorylation lower
  in DOX, splicing higher. But random labels give about as many KEGG sets (AUD-02). PC1 follows the mitochondrial read
  share, which differs between groups. The ribosome and OXPHOS direction depends on adjusting for it (AUD-03).

## Methods

Rules and settings are in the [shared DE pipeline](../../README.md#shared-de-pipeline). Specific to this project:

- **limma-trend instead of DESeq2**, on log2(normalized + 1), because GEO has no raw counts. Fold changes and p-values are
  not numerically comparable to the DESeq2 projects.
- Prepare step: `01_prepare_geo_normalized.R`. The table has 24,012 rows for 17,910 Ensembl IDs. 20 exact copies are
  dropped, then rows of the same gene are summed.
- Design `~ group`. Genes need at least 10 normalized counts in 8 samples.
- Rat annotation: `org.Rn.eg.db`, KEGG `rno`, STRING taxon 10116. STRING needs 2 DEGs, so it is skipped.
- `arrayWeights` was tested and is off. The weights followed PC1, not the groups, and inflated the p-values.

## Running

```bash
snakemake -n --use-conda             # dry-run
snakemake --use-conda --cores 2
```

## Data

GEO [GSE236404](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE236404), PMID 38225896; raw reads in SRA, PRJNA990762.
Please cite the original authors.
