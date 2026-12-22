# Proteomics: the mouse hippocampal proteome after chemotherapy

Snakemake + R comparison of the hippocampal proteome of ACT-treated and sham-treated mice.
ACT is doxorubicin + cyclophosphamide, then paclitaxel.
This is an independent re-analysis of public label-free data from McElroy et al. (2020).

**Report:** [Hippocampal proteome: ACT vs Sham](https://arlindomatias.github.io/omics-analyses/proteomics/reports/report.html), with figures, tables and limitations.

## Results

- **Nothing differs at FDR < 0.05**, among 4,654 proteins and 4,432 GO and KEGG sets. The smallest protein FDR is 0.059,
  for Antkmt. It passes in 2 of 6 alternative analyses, but permuted labels also give single proteins.
- **This does not rule out an effect.** With 4 animals per group, only changes of about 5-fold are detected reliably.
  A 2-fold change would need about 15 per group.
- **Fold changes follow protein mass**, even between animals of the same group. Differences in sets of small proteins,
  such as the ribosome, cannot be assigned to the treatment.
- **Hypothesis only:** chromatin and DNA-binding proteins tend to be lower in ACT. There is no support at the FDR level,
  and protein extraction could explain it.

## Data

| | |
|---|---|
| Study | McElroy et al. *Int J Mol Sci* 2020;21(5):1867. [doi:10.3390/ijms21051867](https://doi.org/10.3390/ijms21051867) |
| Samples | Hippocampus of 4-month-old female C57BL/6 mice, about four weeks after treatment; n = 4 per group |
| Input | Raw iBAQ from Table S1 of the [supplement](https://www.mdpi.com/1422-0067/21/5/1867/s1), stored as `data/ijms-730741-SI.xlsx`. SHA-256 `920fda61dda149de6cd05481bc9fa4605dc62e3bac6524246baa79de448aad2e` |
| Raw files | PRIDE [PXD017271](https://www.ebi.ac.uk/pride/archive/projects/PXD017271); only the acquisition dates are used, to define the batches |
| Not used | The MnBuOE groups, and the authors' normalized values and statistics |

[bulk-rna-seq](../bulk-rna-seq) covers the hippocampal transcriptome in the same model (GSE295281).

## Methods

1. **Filter.** iBAQ = 0 is missing. Proteins need at least 6 of 8 observed values.
2. **Normalization.** log2, then centering on the median of the proteins quantified in all samples.
3. **Differential abundance.** `limma` without imputation: `~ group + batch`, `eBayes(trend = TRUE)`. The batch is the
   replicate pair, 1-2 vs 3-4. Cutoffs: FDR < 0.05 and |log2FC| > 0.5.
4. **Sensitivity.** Other normalizations, complete proteins only, 50 pooled imputations, batch weights, mass trend removed.
5. **Gene sets.** `limma::camera` on GO and KEGG, before and after removing the mass trend.
6. **Permuted labels.** The analysis is repeated with the 17 other balanced splits, to show what appears by chance.

All parameters are in [`config/config.yaml`](config/config.yaml).

## Workflow

Code is in [`../scripts/proteomics/`](../scripts/proteomics).

| Rule | Script | Output |
|---|---|---|
| `prepare` | `prepare.sh` | `data/processed.csv` |
| `kegg_annotation` | `kegg_annotation.sh` | `cache/kegg/`, `data/kegg_release.tsv` |
| `limma_analysis` | `ACT_mcelroy_limma_ijms730741.R` | `results/`, `plots/` |
| `report` | `report.py` | `reports/report.html` |

| Table in `results/` | Contents |
|---|---|
| `ACT_vs_Sham_limma_all.csv` | Every tested protein |
| `ACT_vs_Sham_limma_DE.csv` | Proteins that pass the cutoffs; currently empty |
| `sensitivity_models.csv` | Alternative analyses |
| `gene_sets_camera.csv` | GO and KEGG sets |
| `follow_up_sets.csv` | Chromatin and DNA-binding sets |
| `permuted_labels.csv` | Real and permuted labels |
| `run_summary.csv` | Key numbers read by the report |

## Running

Requires Linux (x86-64), Conda and Snakemake 9. Environments are created automatically, from `envs/`.
The first run downloads the KEGG tables; `enrichment.run_kegg: false` skips them.

```bash
git clone https://github.com/arlindomatias/omics-analyses.git
cd omics-analyses/proteomics
snakemake -n                                             # dry run
snakemake --cores 1 --use-conda --conda-frontend conda   # full run
```

A fresh clone schedules every step, because Git does not keep file times. To rebuild only the report:

```bash
snakemake --cores 1 --use-conda --conda-frontend conda kegg_annotation
snakemake --touch --cores 1
snakemake --cores 1 --use-conda --conda-frontend conda --rerun-triggers mtime --force reports/report.html
```

## Citation and license

Please cite McElroy et al. (2020) when using these data. The input file is theirs, under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
Code and analysis outputs: [MIT](../LICENSE) © 2026 Arlindo César Matias Pereira.

Reviewed in the [multi-agent audit of 2026-12-18](https://github.com/arlindomatias/multiagent-audit/blob/main/audits/omics-analyses/proteomics/2026-12-18/README.md).
