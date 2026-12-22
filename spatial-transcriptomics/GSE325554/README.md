# Paclitaxel and the mouse brain: Visium spatial transcriptomics (GSE325554)

Coronal brain hemisections of p16-3MR mice, 6 months after paclitaxel (**PTX**) or vehicle (**Ctrl**).
Paclitaxel was given at 5 mg/kg/day in 2 cycles. There is one section per mouse, n = 2 per group.
The PTX + ABT263 and PTX + ganciclovir sections of the series are excluded.

The analysis is at spot level. The hippocampus pseudobulk of the same sections is in
[bulk-rna-seq](../../bulk-rna-seq/analysis_from_geo_data/GSE325554).

**Report:** [Spatial transcriptomics of the mouse brain](https://arlindomatias.github.io/omics-analyses/spatial-transcriptomics/GSE325554/reports/report.html)

## Results

With 2 mice per group, all differences are exploratory. 10,273 spots remain after QC.

- **Hippocampus:** 18 up and 48 down DEGs. Astrocyte and microglia/complement genes (*Atp1a2*, *Kcnj10*, *Fam107a*, *Htra1*,
  *C1qb*, *B2m*) and *Ptgds* are higher in PTX. Neuronal genes (*Grin2b*, *Ddn*, *Map2*, *Camk2n1*, *Camkv*) are lower.
  GSEA agrees: synapse terms lower, complement and interferon-α higher.
- **Hotspots:** both PTX sections have senescence (SenMayo) and reactive-astrocyte hotspots in the hippocampus, in 2 to 4%
  of its spots. They are rare or absent in the controls.
- **Niches:** the niche of reactive astrocytes and disease-associated microglia is more frequent in PTX, 5.5 to 7.3% of the
  spots vs 2.8 to 4.5%.
- **Oxidative phosphorylation** is higher in PTX in most domains. This may be technical, from tissue or RNA quality.
- **Thalamus, hypothalamus and cortex** have many DEGs, but the sections contain different nuclei and areas. Part of the
  difference is anatomical.

## Pipeline

Scripts are in [`../../scripts/visium/`](../../scripts/visium), settings in `config.yaml`.

| Rule | What it does | Main outputs |
|---|---|---|
| `load` | Space Ranger files to one AnnData | `data/adata_raw.h5ad`, `results/samples.csv` |
| `qc` | Spots: ≥ 200 UMIs, ≥ 150 genes, ≤ 30% mitochondrial; genes in ≥ 10 spots | `results/qc_summary.csv` |
| `cluster` | 3,000 HVGs, PCA, Harmony, Leiden; clusters labelled as anatomical domains | `results/domain_annotation.csv`, `results/spots.csv` |
| `spatial_stats` | Moran's I per section, neighbourhood enrichment | `results/spatially_variable_genes.csv`, `results/nhood_enrichment.csv` |
| `gene_sets` | Downloads the MSigDB mouse sets | `cache/msigdb/` |
| `signatures` | Cell-type, glial, SenMayo, senescence and inflammation scores per spot | `results/signature_scores.csv` |
| `niches_hotspots` | k-means niches, Getis-Ord Gi* hotspots | `results/niches.csv`, `results/niche_frequencies.csv`, `results/hotspots.csv` |
| `spatial_de` | PTX vs Ctrl inside each domain, Wilcoxon | `results/spatial_de.csv`, `results/spatial_de_summary.csv` |
| `enrichment` | Preranked GSEA per domain, Hallmark and GO BP | `results/gsea.csv` |
| `session_info`, `report` | Package versions and report | `reports/sessionInfo.txt`, `reports/report.html` |

## Key decisions

- **Low QC cutoffs.** White-matter spots have few UMIs, and a cutoff of 500 removed the fiber tracts.
- **Domains.** 20 clusters give 8 domains. A mitochondrial-dominated cluster is excluded as low quality. The reticular
  thalamic cluster is relabelled by hand in `domains.override`.
- **Equal depth before DE.** Median UMIs per spot range from about 7 k to 15 k. Without downsampling, the deeper PTX sections
  gave mostly up-regulated genes.
- **DEG rule.** padj < 0.05, |log2FC| > 0.25, and the same direction in all four PTX vs Ctrl section pairs. Spots of one
  section are not independent replicates.
- **Technical genes are not tested:** mitochondrial, ribosomal, haemoglobin, *Malat1*, *Gm42418*, *Lars2*, *Cdr1os*.

## Running

`$DATA/GSE325554/GSE325554_RAW` must hold the extracted GEO `GSE325554_RAW.tar`, 371 MB.
The first run needs internet access. The full run takes about 15 minutes.

```bash
export DATA=/path/to/large/storage
snakemake -n --use-conda             # dry-run
snakemake --use-conda --cores 4
```

Changes in `config.yaml` do not trigger reruns: use `-R <rule>`.

## Data

GEO [GSE325554](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE325554), BioProject PRJNA1440463, Space Ranger 1.2.1.
Please cite the original authors.
