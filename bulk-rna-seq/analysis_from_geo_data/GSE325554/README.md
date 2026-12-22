# Paclitaxel and the mouse hippocampus: Visium pseudobulk (GSE325554)

Brain sections of p16-3MR mice, 6 months after paclitaxel (**PTX**) or vehicle (**Ctrl**), n = 2 per group.
Paclitaxel was given at 5 mg/kg/day in 2 cycles. The platform is 10x Visium.
The PTX + ABT263 and PTX + ganciclovir groups of the series are not used.

The hippocampal spots of each section are summed and analysed like bulk RNA-seq.
The spot-level analysis of all regions is in [spatial-transcriptomics](../../../spatial-transcriptomics/GSE325554).

**Report:** [Differential expression and enrichment](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/analysis_from_geo_data/GSE325554/reports/report.html)

## Results

Exploratory: n = 2 per group, and power is very low. 11,632 genes tested.

- **4 DEGs:** *Tac2*, *Hbb-bs* and *Hbb-bt* up, *Phyhip* down in PTX. Haemoglobin genes point to blood, and *Tac2* to
  neighbouring tissue, not to a hippocampal response. 52 genes have p < 0.01, against about 116 expected by chance.
- **Ctrl1 is a weak section.** It has a median of 2.6 k UMIs per spot, vs 11 to 17 k in the others. It separates on PC1,
  71% of the variance, and drives much of the contrast.
- **GSEA:** 327 GO terms and 46 KEGG pathways. Ribosome and oxidative phosphorylation are higher in PTX, synapse terms
  lower. Ribosome and OXPHOS genes also follow sequencing depth, so Ctrl1 may contribute.

## Methods

Rules and settings are in the [shared DE pipeline](../../README.md#shared-de-pipeline). Specific to this project:

- Prepare step: `01_prepare_visium.R`. Whole sections are cut at different levels, so only hippocampal spots are used:
  1. Each spot gets the mean z-score of hippocampal markers (*Prox1*, *C1ql2*, *Dsp*, *Spink8*, *Fibcd1*, *Zbtb20*, *Hpca*).
  2. Spots scoring above 0.75 are kept in connected groups of at least 10.
  3. The selection grows by one ring of neighbours.
- This gives 123 to 205 spots per section, shown in `plots/region_spots.png`.
- Design `~ group`. Genes need at least 10 counts in 2 sections.

## Running

Raw files, 371 MB, are downloaded to `$DATA/GSE325554/GSE325554_RAW` when missing.

```bash
export DATA=/path/to/large/storage
snakemake -n --use-conda             # dry-run
snakemake --use-conda --cores 2
```

## Data

GEO [GSE325554](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE325554), BioProject PRJNA1440463.
Please cite the original authors.
