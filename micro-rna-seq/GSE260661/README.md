# Circulating miRNAs during FOLFOX chemotherapy (GSE260661)

Plasma small RNA-seq of **8 colorectal cancer patients** on FOLFOX: 5-fluorouracil, leucovorin and oxaliplatin.
Each patient was sampled **twice**, after 2 to 3 cycles (*early*) and after 6 to 8 cycles (*late*).
Peripheral neuropathy (CIPN) was graded with NCI-CTCAE at each draw.

**Report:** [Plasma microRNAs and neuropathy](https://arlindomatias.github.io/omics-analyses/micro-rna-seq/GSE260661/reports/report.html)

## Results

119 miRNAs tested. The lists are exploratory.

| Model | FDR < 0.05 | Smallest FDR | p < 0.01 (expected by chance) |
|---|---|---|---|
| `paired` | 0 | 0.135 | 3 (1.2): miR-146a-5p, miR-6836-3p, miR-3960, all up |
| `unpaired` | 1 (let-7a-3p, up) | 0.020 | 2 (1.2): let-7a-3p, miR-6836-3p, both up |
| `cipn_worsening` | 0 | 0.878 | 0 (1.2) |

- **The paper's candidates do not survive correction.** miR-3184-5p is up in 6 of 8 patients (p = 0.077, FDR 0.76).
  miR-222-3p is up in 7 of 8 (p = 0.011, FDR 0.32). Both are near zero in some draws and abundant in others.
- **Dispersion is very high**, with a common BCV of about 1.3. Patient S6 differs from the others at both draws.
- **Enrichment:** 74 GO BP and 48 KEGG terms, led by Toll-like receptor, NF-κB and cytokine signalling. Most targets come
  from miR-146a-5p, so the terms mostly reflect what is known about that miRNA.

## What is different from the paper

- **Paired test.** Every patient received FOLFOX, so there is no untreated control. The analysis tests the change within
  each patient. The authors compared the draws as independent groups; that model is kept as `unpaired`.
- **Corrected metadata.** GEO lists almost every late draw as "7 cycles & grade 2". Cycles, grades and doses come from
  Table 1 of the paper. The differences are in `results/geo_metadata_check.tsv`.
- **Multiple-testing correction**, and a model of the CIPN grade change, `cipn_worsening`.

## Methods

Scripts are in [`../../scripts/mirna/`](../../scripts/mirna), settings in `config.yaml`.

| Rule | Script | Main outputs |
|---|---|---|
| `prepare` | `01_prepare_geo.R` | `data/counts.csv`, `data/colData.csv`, `results/library_qc.tsv` |
| `differential` | `02_differential_expression.R` | `results/de_<model>.csv`, `results/de_summary.tsv`, `results/candidates.tsv` |
| `targets` | `03_targets.R` | `cache/multimir/validated_targets.tsv` |
| `kegg_annotation` | curl | `cache/kegg/hsa_*.tsv` |
| `enrichment` | `04_target_enrichment.R` | `results/de_mirna_targets.csv`, `results/target_enrichment_{GO,KEGG}.csv` |
| `report` | `report.py` | `reports/report.html` |

- **Filter.** At least 10 reads in 8 samples, which keeps 119 of 2,588 miRNAs. TMM normalization.
- **Models.** edgeR quasi-likelihood. Positive log2FC means higher in the late draw.
  - `paired`, primary: `~ patient + timepoint`
  - `unpaired`: `~ timepoint`
  - `cipn_worsening`: `~ patient + timepoint + late_delta_grade_c`
- **DE miRNAs.** **Unadjusted p < 0.01** and |log2FC| > 0.5, because nothing passes FDR in the paired model. FDR is in
  every table.
- **Enrichment.** GO BP and KEGG over-representation of validated targets, from miRTarBase strong evidence and miRecords.
  The background is the targets of all 119 miRNAs.

## Running

```bash
snakemake -n --use-conda             # dry-run
snakemake --use-conda --cores 2
```

`targets` and `enrichment` need internet access.

## The paper

Ju Y, Baek DH, Choi GE, Jang A. *Exploring microRNA patterns as biomarkers of FOLFOX chemotherapy-induced peripheral
neuropathy in patients with colorectal cancer.* BBA Mol Basis Dis 1870 (2024) 167209,
[doi:10.1016/j.bbadis.2024.167209](https://doi.org/10.1016/j.bbadis.2024.167209). Please cite it when using these data.

This section records what is needed to read the results. The PDF is not kept.

**Design.** 43 plasma samples from 35 patients, Pusan National University Hospital, June 2020 to February 2022 (ethics
H-1803-014-065, CRIS KCT0005353). Group 1 had ≤ 3 cycles and group 2 had ≥ 6. Eight patients were sampled in both groups:
these are the 16 sequenced samples, in GEO. The other 27 were sampled once, for qPCR validation, and have no sequencing data.
CIPN was graded with CTCAE v4.03. Blood was drawn in the morning and centrifuged at 3,000 g for 10 min at 4 °C; plasma was
stored at −20 °C.

**Sequencing cohort** (Table 1, `data/samples.tsv`). `G1_S<n>` and `G2_S<n>` are the same patient.

| Patient | Age | Sex | 1st draw: cycles, grade | 2nd draw: cycles, grade | Oxaliplatin (mg), 1st → 2nd | T | N | TNM |
|---|---|---|---|---|---|---|---|---|
| S1 | 62 | F | 2, grade 1 | 7, grade 3 | 242 → 847 | T4 | N1 | IIIB |
| S2 | 68 | F | 3, grade 1 | 7, grade 2 | 342 → 798 | T2 | N0 | I |
| S3 | 56 | F | 3, grade 1 | 8, grade 2 | 378 → 1008 | T3 | N0 | IIA |
| S4 | 58 | M | 2, grade 1 | 6, grade 1 | 314 → 942 | T4a | N0 | IIB |
| S5 | 64 | M | 3, grade 2 | 8, grade 3 | 443 → 1176 | T3 | N2b | IIIC |
| S6 | 71 | M | 3, grade 2 | 7, grade 2 | 471 → 1099 | T2 | N1 | IIIA |
| S7 | 59 | F | 2, grade 1 | 6, grade 2 | 270 → 810 | T4a | N1b | IVB |
| S8 | 61 | M | 3, grade 1 | 8, grade 3 | 501 → 1328 | T4a | N0 | IIB |

**Validation cohort** (Table 2, not in GEO). Age, sex, T, N and TNM stage did not differ between the groups.

| | Group 1 | Group 2 |
|---|---|---|
| Patients | 12, 6 F / 6 M | 15, 7 F / 8 M |
| Median age | 60 (47–72) | 61 (52–71) |
| Cycles | 2: 4 patients; 3: 8 | 6: 5 patients; 7: 6; 8: 4 |
| CTCAE grade (p < 0.001) | 1: 9 patients; 2: 3 | 1: 2 patients; 2: 8; 3: 5 |
| Oxaliplatin, mg (p < 0.0001) | 366.5 ± 82.9 | 974.7 ± 174.5 |

**Laboratory methods.**

- TRIzol extraction, NanoDrop 2000, NEBNext Multiplex Small RNA kit, 75 bp single-end. The paper says NextSeq500, GEO says
  NextSeq 550.
- Reads were mapped to miRBase with Bowtie2 and normalized with TMM + CPM in edgeR.
- qPCR: miRCURY LNA RT and SYBR Green kits, QuantStudio 7 Flex, in triplicate, 2^−ΔCt against the spike-in cel-miR-39-3p.
- Primers: miR-222-3p `AGCUACAUCUGGCUACUGGGU`, miR-3184-5p `UGAGGGGCCUCAGACCGAGCUUUU`, cel-miR-39-3p
  `UCACCGGGUGUAAAUCAGCUUG`.
- ELISA: cortisol (Thermo Fisher EIAHCOR); epinephrine, norepinephrine and dopamine (Abnova).
- Statistics: Mann-Whitney U, SPSS 26 and GraphPad Prism 10.

**Differential expression** (Table 4). ExDEGA 4.0.3, unadjusted p < 0.05 and "log fold-change > 2", although the table reports
linear fold changes. Two miRNAs were reported, both higher in group 2. Negative values are group 1 relative to group 2.

| miRNA | Fold change | p |
|---|---|---|
| hsa-miR-222-3p | −2.546 | 0.010 |
| hsa-miR-3184-5p | −2.665 | 0.025 |

**Other findings.**

- **qPCR.** miR-222-3p did not differ. miR-3184-5p was lower in group 1 (p < 0.05). ROC for CIPN: AUC 0.7806, cut-off < 0.5450,
  specificity 75.00% (95% CI 43–95%), sensitivity 73.33% (45–92%).
- **Hormones.** Cortisol was higher in group 2: 134.9 ± 20.0 vs 101.1 ± 25.1 ng/ml, p < 0.001. Epinephrine (p = 0.98),
  norepinephrine (p = 0.59) and dopamine (p = 0.32) did not differ.
- **Predicted targets of miR-3184-5p** (miRDB, miRWalk and miRNet): SOX12, CBX6, LASP1, NAV1, NACC1, SPATA2, WASF2, ASPH,
  WIPF2, WFIKKN2, ZBTB46. GO terms: Fc-gamma receptor signalling, Arp2/3 actin nucleation, actin cytoskeleton. KEGG terms:
  Yersinia and pathogenic *E. coli* infection, adherens junction, Fc-gamma R phagocytosis, choline metabolism in cancer.
- **Conclusion of the authors.** miR-3184-5p and cortisol are putative biomarkers of FOLFOX-induced CIPN.
