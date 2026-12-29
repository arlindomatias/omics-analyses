# Plasma microRNA sequencing (miRNA-seq)

> Folder of `~/github/omics-analyses` since 2026-12-18 (before: its own repository). Older notes below may use the former paths: the scripts
> are now in `scripts/<role>/` at the repository root. Repository-wide notes: `CLAUDE.md` at the root.

Snakemake + R workflows for small RNA-seq (circulating miRNA) of public GEO datasets on chemotherapy side
effects. Same conventions as the `bulk-rna-seq` repository (`~/github/bulk-rna-seq/CLAUDE.md`): read it for
anything not covered here. Own git repository at `~/github/micro-rna-seq` (moved out of `~/github/projects` on 2026-11-21, before
the first commit; it was never tracked there).

The data are **sequencing counts, not microarrays** (the folder was called `micro-rna-array` until
2026-11-21 and was renamed).

| Project | Dataset | Role |
|---|---|---|
| `GSE260661/` | GSE260661 | Human plasma small RNA-seq, colorectal cancer patients on FOLFOX; paired edgeR (≥6 vs ≤3 cycles) → validated targets → GO/KEGG over-representation |

## Standard project layout (mandatory, same as bulk-rna-seq)

| Folder | Contents | Not allowed |
|---|---|---|
| `data/` | Inputs (GEO count files, curated `samples.tsv`), `colData.csv`, `counts.csv`, intermediate objects (`*.rds`) | Heavy files (go to `$DATA/<dataset>/`) |
| `results/` | Final results as **tables only** (`.csv`/`.tsv`) | Plots, HTML, R objects |
| `plots/` | All figures (`.png`) | Tables |
| `../scripts/envs/` | Shared conda environments `bulk-de` (R) and `report`, each with its lock | |
| `reports/` | `report.html` (self-contained, start to end of the pipeline) and `sessionInfo.txt` | R Markdown sources |

Extra folders: `logs/` (one log per rule), `cache/` (downloads: miRNA targets, KEGG). Paper PDFs are not kept: their key
information goes into the project README (section "The paper").

Shared scripts live at the repository level, not inside the projects:

| Path | Contents |
|---|---|
| `scripts/html_report.py` | HTML report builder; **copy of `bulk-rna-seq/scripts/html_report.py`, keep identical** |
| `scripts/mirna/00_common.R` | Setup sourced by every R step (log sink, config, DE criterion, `save_plot`) |
| `scripts/mirna/01_prepare_geo.R` | GEO per-sample count files + `samples.tsv` → `counts.csv`, `colData.csv`, `dge_raw.rds`; checks GEO characteristics against `samples.tsv` |
| `scripts/mirna/02_differential_expression.R` | Filtering, TMM, QC plots, edgeR quasi-likelihood for every model in `config.yaml` `models:` |
| `scripts/mirna/03_targets.R` | Validated targets (multiMiR: miRTarBase strong evidence + miRecords; TarBase excluded) of the tested miRNAs, cached |
| `scripts/mirna/04_target_enrichment.R` | GO/KEGG over-representation of the targets of the DE miRNAs (universe = targets of all tested miRNAs) |
| `scripts/mirna/report.py` | `reports/report.html` |

Rules (inherited from bulk-rna-seq):

- Everything dataset-specific (inputs, models, contrasts, cutoffs, candidate miRNAs, enrichment) is in the
  project's `config.yaml`; scripts stay dataset-agnostic and only run through Snakemake (`script:`).
- Every rule has a `log:`; `reports/report.html` is in `rule all`; figure code is wrapped in
  `# <figure name="<plot stem>">` / `# </figure>` and passed to the report as `code`.
- Reports end with `Report.appendix()`; numbers in the report are computed from the tables, never hard-coded.
- `*.rds`, `logs/`, `cache/`, `.snakemake/` are git-ignored; tables, plots and `CLAUDE.md` are versioned.
- All text written to files is in English.

## Running

```bash
conda activate genomic-variants     # Snakemake 9
cd GSE260661
snakemake -n --use-conda            # dry-run after every Snakefile/config edit
snakemake --use-conda --cores 2
```

`targets` and `enrichment` need internet (multiMiR server, KEGG REST). Delete `cache/` to refresh them.

## Shared analysis rules (miRNA projects)

- Counts: raw read counts per mature miRNA (miRBase names). TMM normalization (edgeR `normLibSizes`).
- Filtering: ≥ `filter.min_count` reads in ≥ `filter.min_samples` samples (bulk-rna-seq rule: 10 reads in
  the smallest group size).
- DE: edgeR quasi-likelihood (`glmQLFit(robust = TRUE)` + `glmQLFTest`). DE miRNAs: `FDR < 0.05` and
  `|log2FC| > 0.5`; **when no miRNA has FDR < 0.05, unadjusted p < 0.01** (exploratory), as in bulk-rna-seq
  (`de.criterion: auto`). `de.criterion: pvalue` forces p < `de.pvalue_fallback` in every model, and `padj`
  forces FDR. `deg_criterion()` in `00_common.R`; `report.py` mirrors it.
  Changing `de:` in config does not make Snakemake rerun: use `--forcerun differential`.
- Several models per dataset (`models:` in config), each with its own design and coefficient; one table
  per model (`results/de_<model>.csv`) and one row per model in `results/de_summary.tsv`.
- Target enrichment uses **validated** targets only (no predictions), with the targets of all tested miRNAs
  as the universe.

## Project notes

### `GSE260661` (added 2026-11-21)

- Ju Y, Baek DH, Choi GE, Jang A. *Exploring microRNA patterns as biomarkers of FOLFOX chemotherapy-induced
  peripheral neuropathy in patients with colorectal cancer.* BBA Mol Basis Dis 1870 (2024) 167209,
  doi:10.1016/j.bbadis.2024.167209, PMID 38701955. PDF deleted 2026-11-21 (user request);
  its key content (cohorts, Tables 1, 2 and 4, methods, qPCR primers, ROC, cortisol, targets) is in `GSE260661/README.md`.
- Human plasma, TRIzol, NEBNext small RNA kit, NextSeq 550 (GPL21697), 75 bp SE; 2,588 mature miRNAs;
  1.7–5.9 M reads per library, but only ~200–390 miRNAs detected per sample (sparse plasma data).
- **Design: 8 patients sampled twice** (paper Table 1): G1 = first draw at 2–3 FOLFOX cycles, G2 = second
  draw at 6–8 cycles. `G1-S<n>` and `G2-S<n>` are the same patient `S<n>`. There is no untreated control:
  every patient received FOLFOX, so the questions are **within-patient change with cumulative exposure**
  and its relation to **CIPN** (NCI-CTCAE grade).
- **GEO characteristics are wrong for G2**: GEO says 7 cycles / grade 2 for every G2 sample except S1
  (grade 3); the paper gives 6–8 cycles and grades 1–3. G1 matches the paper. `data/samples.tsv` is curated
  from paper Table 1 (cycles, grade, cumulative oxaliplatin dose, age, sex, T, N, TNM); `01_prepare_geo.R`
  writes the GEO-vs-paper comparison to `results/geo_metadata_check.tsv`.
- GEO "time: Day0" carries no information. The 27-patient qPCR validation cohort (paper Table 2) has no
  sequencing data.
- The authors compared G1 vs G2 as **independent groups** (ExDEGA, p < 0.05 unadjusted, FC > 2) and found
  miR-222-3p and miR-3184-5p (higher in G2); only miR-3184-5p held up by qPCR (AUC 0.78). These two are the
  `candidates` in config.
- A correlation check (centred log-CPM) did not recover the pairing except for S6, so the patient effect is
  weak in these data; the pairing is kept in the model because it is part of the design.
- Models (user request 2026-11-21: analyse without a control group):
  1. `paired` — `~ patient + timepoint`: within-patient change, ≥6 vs ≤3 cycles (primary).
  2. `unpaired` — `~ timepoint`: the authors' comparison, for reference.
  3. `cipn_worsening` — `~ patient + timepoint + late_delta_grade_c`: is the change larger in patients
     whose CIPN grade increased more (Δgrade 0, +1 or +2, centred; `late_delta_grade_c` = that value on the late draw, 0 on the early one,
     because R's `timepoint:delta_grade_c` keeps the wrong, non-estimable column)?
- Result (2026-11-21, 119 miRNAs tested): **paired: no FDR < 0.05** (min 0.135); exploratory p < 0.01:
  miR-146a-5p, miR-6836-3p, miR-3960 (all up; 1.2 expected by chance). Unpaired: let-7a-3p FDR 0.02.
  cipn_worsening: nothing (min FDR 0.88). Paper candidates: miR-3184-5p up in 6/8 patients, paired p 0.077,
  FDR 0.76; miR-222-3p up in 7/8, paired p 0.011, FDR 0.32; both on/off (near zero or abundant).
  Common BCV ≈ 1.3. S6 is an outlier at both draws (MDS dim 1, early-draw TMM factor 3.1, very different
  miR-451a/miR-23a-3p ratio); not excluded. miR-23a-3p has 0 reads in several samples.
- Target enrichment: TarBase dropped (Claude's decision 2026-11-21, not yet confirmed by the user: 409 k CLIP pairs, 17.5 k genes =
  the genome). With miRTarBase strong + miRecords: universe 10,078 genes; 463 targets of the 3 exploratory
  miRNAs (miR-146a-5p alone 233) → 74 GO BP, 48 KEGG (TLR, NF-κB, cytokine signalling): mostly miR-146a biology.
- **Rerun on 2026-12-29 with the shared `bulk-de` environment** (edgeR 4.10.7 to 4.8.2). These numbers replace the ones above.
  Paired: min FDR 0.137; exploratory p < 0.01: miR-146a-5p, miR-6836-3p. miR-3960 went from p 0.0078 to 0.0120 and left the list.
  Unpaired: let-7a-3p FDR 0.028; miR-6836-3p went from p 0.0077 to 0.0113 and left the list. cipn_worsening: min FDR 0.91.
  Targets: 420 genes, 77 GO BP, 50 KEGG. The top pathways are the same. log2FC correlation old vs new: at least 0.997.
  The cached multiMiR targets and KEGG tables were kept, so only the package versions changed.
- **DE criterion: unadjusted p < 0.01 in every model** (user decision 2026-11-21, `de.criterion: pvalue`),
  because nothing passes FDR in the paired model. Unpaired then listed let-7a-3p (FDR 0.02) and miR-6836-3p; since 2026-12-29 only let-7a-3p.
- First commit 2026-11-21 in this repository (local; no GitHub remote yet).
