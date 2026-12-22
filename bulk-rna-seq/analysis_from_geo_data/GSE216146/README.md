# Cisplatin and the mouse hippocampus: single-cell pseudobulk (GSE216146)

Hippocampus of 9-week-old female C57BL/6J mice on day 22, cisplatin (**CIS**) vs PBS (**PBS**), n = 3 per group.
The 10x single-cell counts of each sample are summed and analysed like bulk RNA-seq.
The groups with 40 Hz sensory stimulation are not used.

**Report:** [Differential expression and enrichment](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/analysis_from_geo_data/GSE216146/reports/report.html)

## Results

14,789 genes tested, 965 to 2,612 cells per sample.

- **534 DEGs**, 308 up and 226 down in CIS. Up: *Vwf*, *Depp1*, *Sult1a1*, *Adm*, *Cxcl12*, *Itgad*.
  Down: *Hist1h1e*, *Cryab*, *Shtn1*, *Map1b*.
- **GSEA:** 1,644 GO terms and 130 KEGG pathways. Angiogenesis, extracellular space, ribosome and HIF-1 are higher in CIS;
  synapse and axon terms are lower.
- **Composition contributes.** Endothelial cells are 11.6% of the cells in CIS and 7.2% in PBS. No composition change is
  significant after BH, but n = 3 gives little power.
- **Ambient RNA.** Choroid plexus genes (*Ttr*, *Folr1*) stay higher in CIS even without choroid plexus cells. The likely
  source is sample CN2.
- **Neurons are few**, 4.6 to 7.0% of the cells, as usual in adult brain suspensions.

### DE per cell type

This separates changes inside cells from changes in composition (AUD-15).

| Cell type | DEGs up | DEGs down |
|---|---|---|
| Endothelial | 27 | 24 |
| Microglia | 93 | 51 |
| Astrocyte | 21 | 14 |
| Oligodendrocyte | 133 | 98 |
| OPC | 6 | 0 |
| Neuron | 160 | 8 |

- **The vascular signal has both parts.** Pan-endothelial markers (*Pecam1*, *Cldn5*, *Flt1*) do not change inside
  endothelial cells, so their whole-tissue increase is composition. *Vwf*, *Adm*, *Depp1* and *Sult1a1* do rise inside them.
- *Cxcl12* is a DEG in oligodendrocytes, not in endothelium.
- Whole-tissue and cell-type fold changes correlate at 0.58 to 0.76. Only 14 to 183 of the 534 DEGs are tested per type.

## Methods

Rules and settings are in the [shared DE pipeline](../../README.md#shared-de-pipeline). Specific to this project:

- Prepare step: `01_prepare_scrna.R`, from the raw UMI counts and the authors' cell table. The matrix has no barcodes, so its
  row order is checked against the table (r = 0.99999). Symbol updates are in `results/symbol_updates.csv`.
- **Choroid plexus and ependymal cells are left out.** Their share follows the dissection: choroid plexus is 2 to 38% of
  the cells. See `plots/cell_composition.png`.
- Design `~ batch + group`, because the samples were sequenced in two batches. Genes need at least 10 counts in 3 samples.
- `celltype_de` fits the same model per cell type, with at least 20 cells in every sample. Composition is tested with a
  quasi-binomial GLM. Tables: `results/celltype/`, `results/celltype_summary.tsv`, `results/celltype_composition_test.tsv`.

The PBS cells are also the deconvolution reference of [`meta_analysis`](../../meta_analysis).

## Running

Raw files are downloaded to `$DATA/GSE216146/` when missing.

```bash
export DATA=/path/to/large/storage
snakemake -n --use-conda             # dry-run
snakemake --use-conda --cores 2
```

## Data

GEO [GSE216146](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE216146), Kim et al. 2024, PMID 38446899.
Please cite the original authors.
