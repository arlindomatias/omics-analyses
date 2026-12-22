# Doxorubicin and the mouse hippocampus (GSE178812)

Differential expression and enrichment from the count table deposited in GEO.
Hippocampus of young C57BL/6J mice, doxorubicin (**CHEM**) vs sham (**VEH**).
The doxorubicin + MitoQ group of the series is not used.

**Report:** [Differential expression and enrichment](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/analysis_from_geo_data/GSE178812/reports/report.html)

## Results

**42 DEGs**, 5 up and 37 down in CHEM. GSEA, STRING networks and pathway maps are in the report.

## Methods

Rules and settings are in the [shared DE pipeline](../../README.md#shared-de-pipeline). Specific to this project:

- Prepare step: `01_prepare_geo.R`. Groups come from the GEO sample titles.
- Design `~ group`. Genes need at least 10 counts in 3 samples.
- **Gene symbols.** Excel had turned 27 symbols of the deposited table into dates. 23 are mapped back to their gene.
  The four rows of 1-Mar and 2-Mar are ambiguous and are dropped. Outdated symbols are updated when the alias is unique.
  Every change is in `results/symbol_updates.csv`.
- STRING literature and network-neighbour categories are left out of the significant-term tables.

## Running

```bash
snakemake -n --use-conda          # dry-run
snakemake --use-conda --cores 2
```

## Data

GEO [GSE178812](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE178812), PMID 34147619. Please cite the original authors.
