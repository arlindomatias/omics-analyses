# Cyclophosphamide and mouse blood leukocytes (GSE27422)

Peripheral blood leukocytes of DBA/2 mice, untreated vs 1, 2 and 5 days after one dose of cyclophosphamide (CTX, 83 mg/kg i.p.).
The analysis starts from the raw two-colour GenePix files in GEO.

**Report:** [Leukocytes after cyclophosphamide](https://arlindomatias.github.io/omics-analyses/microarray/GSE27422/reports/report.html)

## Results

| Contrast | Probes FDR < 0.05 | DE up | DE down | GSEA GO / KEGG |
|---|---|---|---|---|
| CTX_D1 vs CTRL | 834 | 65 | 29 | 0 / 2 |
| CTX_D2 vs CTRL | 1,195 | 30 | 122 | 0 / 0 |
| CTX_D5 vs CTRL | 189 | 9 | 21 | 22 / 3 |
| F-test (any) | 1,905 | | | |

- **The response is early and transient**, as in the paper. On the PCA, days 1 and 2 separate from the controls and day 5
  is back with them.
- **Day 2, up:** myeloid and inflammatory genes (*S100a9*, *Csf3r*, *Trem1*, *Il1rn*, *Chi3l1*, *Lrg1*, *Fpr2*, *Clec7a*, *Stat3*).
- **Day 5, down:** NK and B-cell genes (*Klrd1*, *Nkg7*, *Klra3*, *Ms4a1*, *Cd22*), NK cytotoxicity and antigen presentation.
- *Il17a* is higher at days 1 and 2, in line with the Th17 signature of the paper.
- **Interpret single genes with care.** Some strong probes have non-blood gene names (*Lce1d*, *Fgf4*, *Myf6*, *Klk11*).
  Cross-hybridization or outdated annotation is likely.
- GSEA finds few sets at days 1 and 2. The array covers about 9,800 genes, and many changes are small.
- Probe values agree with the authors' GEO values: Pearson 0.89 to 0.97 per array.

## Design

| | |
|---|---|
| Platform | GPL13209, MICROCRIBI Mouse 13K oligo array, 13,443 probes, 32 print-tip blocks |
| Channels | Sample in Cy5, common reference in Cy3: a pool of untreated bone-marrow RNA |
| Scanner | GenePix 4200A, GenePix Pro 6.0 |
| Slides | CTRL 4, CTX_D1 4, CTX_D2 4, CTX_D5 3; one mouse per slide, day 5 replicate 2 is missing |

- **GEO shows 30 samples, but there are 15 slides.** Every probe is printed twice per slide, and GEO lists each slide twice
  with the same `.gpr` file. Using the 30 as samples would be pseudo-replication. Each slide is read once here.
- GEO also calls the reference pool "treated" in one field. The description as untreated is taken as correct.

## Methods

Scripts are in [`../../scripts/microarray/`](../../scripts/microarray), settings in `config.yaml`.

| Rule | Script | Main outputs |
|---|---|---|
| `prepare` | `01_prepare_genepix.R` | `data/rg_raw.rds`, `data/colData.csv`, `data/probe_annotation.csv`, `results/arrays.tsv` |
| `differential` | `02_differential_expression.R` | `results/de_<contrast>.csv`, `results/de_any_time.csv`, `results/de_summary.tsv` |
| `kegg_annotation` | curl | `cache/kegg/mmu_*.tsv` |
| `enrichment` | `03_enrichment.R` | `results/GSEA_{GO,KEGG}_<contrast>.csv`, `results/enrichment_STRING.csv`, PPI tables |
| `report` | `report.py` | `reports/report.html` |

1. **Annotation.** RefSeq to Entrez with `org.Mm.eg.db`, then exact gene name: 10,173 + 751 of 13,443 probes.
2. **Normalization.** `normexp` background with offset 50, print-tip loess, then scale between arrays. Flagged spots get weight 0.
3. **Filter.** Entrez ID, and intensity above the 95th percentile of the empty spots in 3 arrays: 10,326 probes, 9,846 genes.
4. **limma.** `~ 0 + group`, `duplicateCorrelation` for the duplicate spots, `eBayes(trend = TRUE, robust = TRUE)`, and an
   F-test across the contrasts.
5. **DE probes.** FDR < 0.05 and |log2FC| > 1. If a contrast has no probe at that FDR, unadjusted p < 0.01 is used.
6. **Enrichment.** GSEA on the moderated t, one probe per gene. STRING v12 (score ≥ 700) and pathview for day 1.

## Running

Raw files, 96 MB, are downloaded to `$DATA/GSE27422/GSE27422_RAW` when missing. Enrichment needs internet access.

```bash
export DATA=/path/to/large/storage
snakemake -n --use-conda             # dry-run
snakemake --use-conda --cores 2
```

Changing `de:` or `arrays:` in `config.yaml` does not trigger a rerun: use `--forcerun differential`.

## The paper

Moschella F et al. *Unraveling cancer chemoimmunotherapy mechanisms by gene and protein expression profiling of responses to
cyclophosphamide.* Cancer Res 2011;71:3528–39, [doi:10.1158/0008-5472.CAN-10-4523](https://doi.org/10.1158/0008-5472.CAN-10-4523),
PMID 21444678. Please cite it when using these data. GSE27422 is the blood part of SuperSeries GSE27440.

- CTX changed gene expression early and transiently: danger signals, inflammatory mediators, cytokines, chemokines and a
  Th17-related signature.
- The authors place the best time for adoptive immunotherapy at about day 1 after CTX.
- They normalized with LOWESS in BRB-ArrayTools.
