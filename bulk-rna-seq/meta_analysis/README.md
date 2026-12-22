# Chemotherapy DEGs across datasets (meta-analysis)

Agreement between the six DE projects of this folder, and a random-effects meta-analysis per gene.
Nothing is refitted: the workflow reads the result tables of each project.

**Report:** [Chemotherapy DEGs across datasets](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/meta_analysis/reports/report.html)

## Results

- **The datasets barely agree.** Gene-level Spearman correlations range from -0.16 to 0.35. Only the two doxorubicin
  datasets, GSE178812 and GSE236404, are clearly positive. No gene set is nominally significant in the same direction in
  three or more datasets.
- **There is no meta DEG** with the primary rule. The former z-test rule gives 8 genes, about what permuted data give.
- **No signature is consistent across datasets.** The smallest p is 0.038 (q = 0.34), for oligodendrocyte markers.
- **No cell-type change survives BH** in 53 comparisons. 7 are nominally significant, against about 2.7 expected by chance.
- **Power is limited.** Datasets without DEGs exclude large changes, not moderate ones.

## Datasets

| Dataset | Project | Animals | Sex | Chemo | Treatment regimen | Interval from last dose to tissue collection | DEGs (up / down) |
|---|---|---|---|---|---|---|---|
| GSE295281 | [`../bulk_rna_seq_tximport`](../bulk_rna_seq_tximport) | C57BL/6J mouse (Jackson), 12 weeks at start | female | Doxorubicin + cyclophosphamide (AC), then paclitaxel (T); saline control | DOX 2 mg/kg + CYP 50 mg/kg i.p., once weekly ×4 (days 1, 7, 14, 21); then PTX 5 mg/kg i.p., once weekly ×4 (days 28, 35, 42, 49) | 31 days (derived) <sup>1</sup> | 194 / 295 |
| GSE178812 | [`../analysis_from_geo_data/GSE178812`](../analysis_from_geo_data/GSE178812) | C57BL/6J mouse (Jackson), ~4 months at injection; euthanized at 5 months | male | Doxorubicin; sham = PBS | Single dose of 10 mg/kg i.p. | ~1 month (derived) <sup>2</sup> | 5 / 37 |
| GSE236404 | [`../analysis_from_geo_data/GSE236404`](../analysis_from_geo_data/GSE236404) | Fischer 344 rat (NIA colonies), 6 months at start | male | Doxorubicin | DOX 2 mg/kg i.p., once weekly ×4 | Not reported for the RNA-seq rats; ≈ 3 weeks (derived estimate) <sup>3</sup> | 0 / 0 |
| GSE267844 | [`../analysis_from_geo_data/GSE267844`](../analysis_from_geo_data/GSE267844) | *Rattus norvegicus*; strain and age not reported | male (derived) <sup>4</sup> | Docetaxel (Qilu) | DTX 3 mg/kg i.p., once weekly ×4 | Not reported | 0 / 0 |
| GSE325554 | [`../analysis_from_geo_data/GSE325554`](../analysis_from_geo_data/GSE325554) | p16-3MR mouse (genetic background and supplier not reported), 3 months at start; GEO: 9–10 months at collection | male | Paclitaxel (vehicle: DMSO + saline) | PTX 5 mg/kg/day i.p., two 5-day cycles separated by 7 days (17 days from first to last dose, derived) | ≈ 6 months <sup>5</sup> | 3 / 1 |
| GSE216146 | [`../analysis_from_geo_data/GSE216146`](../analysis_from_geo_data/GSE216146) | C57BL/6J mouse (Jackson), 9 weeks | female | Cisplatin (PBS control) | 2.3 mg/kg i.p., days 1–5 and 11–15, with 5 days of rest in between | 7 days (derived) <sup>6</sup> | 308 / 226 |

"Derived" means the value was calculated from other reported information rather than stated directly by the source.

1. Last injection on day 49, euthanasia on day 80; same cohort.
2. From age at injection (~4 months) to age at euthanasia (5 months); exact number of days not reported.
3. Fig. 1a (experiment timeline): last DOX dose at the start of week 4, euthanasia at week 7.
4. Neither the GEO record nor any linked article states the sex of the GSE267844 rats. It is inferred from the expression data: the Y-linked genes *Eif2s3y* and *Kdm5d* are expressed in all six samples (control and docetaxel), which is expected in males. *Ddx3y*, *Uty* and *Xist* are not in the deposited FPKM table, so only two genes support the inference.
5. The text says "6 months after the PTX protocol"; it is unclear whether this counts from the start or the end of the protocol.
6. Last dose on day 15, collection on the "22nd day from the first" injection; the day-counting convention may shift this by ±1 day.

## Methods

- **DEGs.** Each project keeps its own rule, read from its `de_summary.tsv`: padj < 0.05 and |log2FC| > 0.5.
  The run stops if the counts differ.
- **Gene matching.** Genes are matched by mouse Ensembl ID. Rat genes use their 1:1 ortholog from Ensembl Compara 104.
  Genes without a unique match are left out. If the Compara mouse ID is in no mouse dataset, the symbol is used.
- **Meta-analysis.** `metafor::rma` with REML on the unshrunk log2FC and its SE. Primary rule: genes in at least 3 datasets,
  Knapp-Hartung test, BH, |log2FC| > 0.5 and replication in at least 2 studies. A permutation null and leave-one-dataset-out
  check it. Treatments and log2FC scales differ between datasets.
- **Signatures.** Nine biological signatures and two technical controls, set in advance in `data/signatures.tsv`. Seven are
  published sets, from MSigDB and Liddelow et al. 2017. The DAM, homeostatic microglia and neurogenesis lists are curated
  subsets, flagged in the file.
- **Deconvolution.** Non-negative least squares, with the PBS cells of GSE216146 as reference. On simulated mixtures,
  estimated and true proportions correlate at 0.82 to 0.87 per dataset. Only group contrasts are interpretable, because
  dissociated cells under-represent neurons. The reference has no neighbouring tissue, so dissection cannot be separated.

## Outputs

| File in `results/` | Contents |
|---|---|
| `gene_map.csv` | Every tested gene and its cross-dataset key |
| `all_degs.csv` | One row per DEG and dataset; `stat` is Wald or moderated t, see `stat_type` |
| `design_table.tsv` | Design of every dataset |
| `concordance_genes.tsv`, `concordance_sets.tsv` | Correlation between datasets, by gene and by gene set |
| `pairwise_overlap.csv`, `overlap_directional.tsv` | Shared DEGs of each pair of datasets |
| `meta_random_effects.csv` | Meta-analysis of genes tested in at least 3 datasets |
| `meta_permutation.tsv`, `meta_lodo.tsv` | Permutation null; leave-one-dataset-out |
| `power.tsv` | Smallest detectable log2FC per dataset, 80% power |
| `signature_*.tsv` | Signature scores, effects and meta-analysis |
| `deconvolution_*.tsv` | Cell-type proportions, validation and tests |

## Running

Run the six DE projects first. Scripts are in [`../../scripts/meta/`](../../scripts/meta).
The first run downloads the Compara tables to `cache/compara/`; delete that folder to refresh them.

```bash
snakemake -n --use-conda             # dry-run
snakemake --use-conda --cores 1
```
