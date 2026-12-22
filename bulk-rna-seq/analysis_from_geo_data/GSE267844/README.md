# Docetaxel and the rat hippocampus (GSE267844)

Differential expression and enrichment from the FPKM table deposited in GEO.
Rat hippocampus, docetaxel (**DTX**, n = 3) vs saline (**NC**, n = 3).
The docetaxel + edaravone dexborneol group of the series is not used.

**Report:** [Differential expression and enrichment](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/analysis_from_geo_data/GSE267844/reports/report.html)

## Results

- **No DEGs** among 13,869 genes; the smallest padj is 0.94. The PCA does not separate the groups.
  Only 86 genes have p < 0.01, against about 139 expected by chance.
- The genes highlighted by the original study (*Dbh*, *Fgb*, *Muc6*, *Tnfrsf9*) are not reproduced.
- **GSEA is descriptive only.** It gives 702 GO terms and 42 KEGG pathways: adhesion and migration lower in DTX, splicing,
  proteasome and cell cycle higher. But random labels give about as many KEGG sets (AUD-02).

## Methods

Rules and settings are in the [shared DE pipeline](../../README.md#shared-de-pipeline). Specific to this project:

- **limma-trend instead of DESeq2**, on log2(FPKM + 1), because GEO has no raw counts. Fold changes and p-values are not
  numerically comparable to the DESeq2 projects.
- Prepare step: `01_prepare_geo_normalized.R`. Samples come from the `FPKM.*` columns of the table, which has 24,858 genes.
- Design `~ group`. Genes need FPKM ≥ 1 in 3 samples.
- Rat annotation: `org.Rn.eg.db`, KEGG `rno`, STRING taxon 10116. STRING needs 2 DEGs, so it is skipped.

## Running

```bash
snakemake -n --use-conda             # dry-run
snakemake --use-conda --cores 2
```

## Data

GEO [GSE267844](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE267844), BioProject PRJNA1113364.
Please cite the original authors.
