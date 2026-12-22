# Bulk RNA-seq repository

> Folder of `~/github/omics-analyses` since 2026-12-18 (before: its own repository, `bulk-rna-seq`). Paths below are relative to this folder;
> the scripts are one level up, in `../scripts/`. Repository-wide notes: `../CLAUDE.md`.

Snakemake + R workflows for bulk RNA-seq of public GEO datasets on chemotherapy-induced cognitive
impairment ("chemobrain"). The root `README.md` describes the projects, datasets and shared methods.

| Project | Dataset | Role |
|---|---|---|
| `raw_reads_processing/` | GSE295281 | SRA → FASTQ → FastQC/MultiQC → Salmon → tximport (gene count table) |
| `bulk_rna_seq_tximport/` | GSE295281 | DESeq2 → GSEA GO/KEGG → pathview → STRING, from `txi_gene.rds`; configured by `config.yaml` |
| `analysis_from_geo_data/GSE178812/` | GSE178812 | Same DE/enrichment pipeline, from the count table deposited in GEO |
| `analysis_from_geo_data/GSE236404/` | GSE236404 | Rat; limma-trend on the normalized table deposited in GEO, then the shared enrichment/report |
| `analysis_from_geo_data/GSE267844/` | GSE267844 | Rat; limma-trend on the GEO FPKM table (docetaxel vs saline) |
| `analysis_from_geo_data/GSE325554/` | GSE325554 | Mouse Visium; hippocampus pseudobulk → DESeq2 (paclitaxel vs vehicle) |
| `analysis_from_geo_data/GSE216146/` | GSE216146 | Mouse scRNA-seq (10x); sample pseudobulk → DESeq2 `~ batch + group` (cisplatin vs PBS) |
| `meta_analysis/` | five (not GSE216146 yet) | DEG table, pairwise overlap and random-effects meta-analysis of the five DE projects |

## Standard project layout (mandatory)

Every project folder must have the folders below. They are the minimum: other folders (`logs/`, `cache/`,
`config/`, etc.) are allowed when needed. Scripts are **not** inside the projects: they live in the
repository-level `scripts/` folder (next section).

| Folder | Contents | Not allowed |
|---|---|---|
| `data/` | Inputs (count tables, metadata/`colData`, sample sheets), intermediate objects (`dds.rds`, `txi`, `tx2gene`), small reference/annotation files | Heavy files (see `$DATA` below) |
| `results/` | Final results as **tables only** (`.csv`/`.tsv`): DE tables, GSEA tables, PPI edges/nodes, QC summaries | Plots, images, HTML, R objects |
| `plots/` | All figures (`.png`, `.pdf`, `.svg`), including pathview maps | Tables |
| `envs/` | Conda environment files (+ their `*.linux-64.pin.txt` locks) | |
| `reports/` | `report.html`: a self-contained HTML report that explains the results with figures, **from the start to the end of the pipeline** (input/QC → processing → DE → enrichment → networks). Tool reports (MultiQC) and `sessionInfo.txt` also go here | R Markdown sources (reports are HTML, so projects without R can have one) |

Shared scripts (repository-level `scripts/`):

| Path | Used by | Contents |
|---|---|---|
| `scripts/html_report.py` | every `report` rule | HTML report builder (`Report`, `appendix()`, code folding) |
| `scripts/de/` | `bulk_rna_seq_tximport` and every `analysis_from_geo_data/` project | `00_common.R`, `01_prepare_tximport.R`, `01_prepare_geo.R`, `01_prepare_geo_normalized.R`, `01_prepare_visium.R`, `01_prepare_scrna.R`, `02_differential_expression_and_qc.R` (DESeq2), `02_differential_expression_limma.R`, `03_enrichment.R`, `report.py` |
| `scripts/raw/` | `raw_reads_processing` | `tx2gene.py`, `qc_summary.py`, `tximport.R`, `qc_plots.py`, `report.py` |
| `scripts/meta/` | `meta_analysis` | `gene_map.R`, `collect_degs.R`, `meta_random_effects.R`, `plots.py`, `report.py` |

- Snakefiles call them with paths relative to the project (`../scripts/de/…`); `script:` resolves them from the
  Snakefile folder. Each project keeps its own complete Snakefile (no shared `.smk`).
- The DE scripts must stay dataset-agnostic: anything that differs between datasets goes in `config.yaml`
  (input, `gene_id_type`, groups, cutoffs, filter, enrichment, `seed`). A change in `scripts/de/` affects both
  DE projects: rerun and check both.
- A new data source gets its own `01_prepare_<source>.R` that writes the same contract: `data/dds_raw.rds`
  (`mcols` with `gene_id` and `SYMBOL`) and `data/colData.csv` (built with `build_coldata()`).

Rules:

- **Heavy files never go into the repository**: SRA, FASTQ, BAM, genome/transcriptome FASTA, GTF,
  indices, full Salmon outputs. They go under `$DATA/<dataset>/` (`$DATA=/path/to/datasets`). Read the
  path from the environment (`os.environ["DATA"]` in Snakefiles, `Sys.getenv("DATA")` in R); never hard-code it.
- **Environment files are named after the environment they create**: `envs/<name>.yaml` must contain
  `name: <name>` (e.g. `envs/deseq2.yaml` → `name: deseq2`). The lock file follows the same name:
  `envs/<name>.linux-64.pin.txt`. Update the `.yaml` and the pin together.
- Downloaded annotation files (KEGG KGML/base maps from pathview, STRING tables) go to `cache/`, not to
  `plots/` or `data/`. `sessionInfo.txt` goes to `reports/`.
- Empty required folders keep a `.gitkeep` so they exist in a fresh clone.
- Reports are built in Python by a `report` rule (env `envs/report.yaml`, name `report`):
  `scripts/<de|raw>/report.py` reads `plots/` and `results/` and writes `reports/report.html` with
  the shared module `<repository>/scripts/html_report.py` (floating TOC, Markdown text, embedded figures,
  tables; same look as an R Markdown `html_document`). `report.py` finds it through
  `snakemake.scriptdir` (`script:` runs a temporary copy, so `__file__` does not point to the project).
  The report explains each step in prose, shows numbers computed from the tables (never hard-coded) and
  links to the upstream/downstream project reports. The DE projects share `scripts/de/report.py`;
  project-specific text goes in the rule `params`.
- **Report appendix:** every report ends with `Report.appendix()` (Outputs, Software, Configuration,
  Session info). Pass the project's `envs/*.yaml`, its `config.yaml` (or the Snakefile when there is none)
  and `reports/sessionInfo.txt`; projects whose R step does not write it get a `session_info` rule.
- **Figure code in reports:** wrap the code that makes each plot in `# <figure name="<plot file stem>">` /
  `# </figure>` (R and Python alike), e.g. `# <figure name="volcano">` for `plots/volcano.png`. The report shows
  that block behind a "Show code" button above the figure (pass the scripts as the `code` input of the
  `report` rule). Keep the markers when editing plot code, and add them to every new plot.
- Reports are versioned and published with GitHub Pages (branch `main`, root, `.nojekyll`):
  `https://arlindomatias.github.io/bulk-rna-seq/<project>/reports/report.html`. Commit the rebuilt
  `report.html` together with the results it describes.
- `reports/report.html` is in `rule all`, and the `report` rule takes the plots it embeds as inputs, so a
  missing figure makes Snakemake regenerate it.
- When moving files to match this layout, update every path in the Snakefile, scripts, `config.yaml`,
  READMEs and `.gitignore`, then run `snakemake -n` to confirm nothing reruns unexpectedly
  (use `--rerun-triggers mtime` to keep finished outputs).

Other conventions shared by all projects:

- Pipelines are Snakemake workflows (Snakefile named `Snakefile`). New steps are rules, not scripts run by hand.
  Every rule has a `log:` under `logs/`.
- Dataset-specific values (groups, covariates, excluded samples, filters, cutoffs, pathways) live in
  `config.yaml`, not in scripts.
- `*.rds` files are git-ignored; tables, plots and `CLAUDE.md` are versioned.
- All text written to files is in English.

## Running

```bash
conda activate genomic-variants     # Snakemake 9; the system snakemake 7 wrongly flags finished steps for rerun
snakemake -n --use-conda            # dry-run: always run after editing a Snakefile/config
snakemake --use-conda --cores 2
```

- Machine: 15 GB RAM, ~59 GB free on the local SSD, `$DATA` is a mechanical HD. Conda is in `~/anaconda3`;
  rule envs are built by Snakemake in `.snakemake/conda/`.
- Changing input paths makes Snakemake 9 want to rerun everything: use `--rerun-triggers mtime`.
  Like `--resources`, `--rerun-triggers` consumes every following argument: put explicit targets before it.
- Snakemake started with `nohup setsid` ignores SIGINT: stop it with `kill -TERM -<pgid>`, check for orphan
  processes (`pgrep -a fasterq-dump`), then restart with `--rerun-incomplete`.
- When checking numeric files with `awk`, use `LC_ALL=C awk ...` (the pt_BR locale misreads decimals), or Python.

## Shared analysis rules (DE projects)

- Filtering: ≥ 10 counts in at least *k* samples. DESeq2 with `fitType = "local"`; DEGs are
  `padj < 0.05` and `|log2FC| > 0.5`; positive log2FC = higher in the treated group.
- **No significant FDR → unadjusted p < 0.01** (user decision 2026-11-19): when no gene has `padj < de.padj`,
  DEGs are `pvalue < de.pvalue_fallback` (0.01 in every config) and `|log2FC| > lfc`, flagged as exploratory.
  One rule, `deg_criterion()` in `00_common.R` (used by both 02 scripts and 03); `report.py` mirrors it.
  `de_summary.tsv` records `deg_criterion` / `deg_cutoff`.
  **Superseded by the audit decision of 2026-12-14 (applied in audit stage 2):** one DEG rule for every
  analysis, `padj < 0.05` and `|log2FC| > 0.5`, with the apeglm-shrunken LFC in DESeq2 projects and the limma
  logFC in limma projects; no fallback (no gene at FDR < 0.05 = 0 DEGs; STRING, DEG heatmap and meta DEG overlap
  skipped for that dataset).
- GSEA ranked by the Wald statistic, BH adjustment, fixed seed. STRING v12.0, taxon 10090, score ≥ 700,
  all tested genes as background.
- Group labels must be valid R names (`ACT`, not `AC-T`), otherwise `lfcShrink(coef = ...)` fails.

## Audit 2026-12-14 (in progress; report in `~/github/multiagent-audit/audits/omics-analyses/bulk-rna-seq/2026-12-14/README.md`)

Multi-agent audit of all 8 projects (findings AUD-01..45). User decisions (2026-12-14), section 6 of the report:

1. One DEG rule: `padj < 0.05` and `|log2FC| > 0.5` (apeglm LFC for DESeq2, limma logFC); fallback removed.
2. GSE295281: **exclude SRR33247678** (probable XO female); keep the Salmon/tximport counts (no reprocessing,
   authors' matrix not used). The DE signal is a tissue-composition axis of the punch (thalamic vs hippocampal
   markers; present even within saline): add marker QC, a score-adjusted sensitivity model and report text with
   both causes (dissection vs treatment-related tissue loss, which the user observes in treated animals).
3. Meta inclusion criteria: rodent; systemic chemotherapy vs vehicle (no intervention/rescue arms: the aim is the
   chemotherapy effect alone); hippocampus or subregion; gene-level data; n ≥ 2/group; time as moderator.
   GSE216146 enters; GSE325554 stays, flagged. Primary: k ≥ 3, Knapp-Hartung, replication (same sign, p < 0.05
   in ≥ 2 studies), permutation FDR, concordance section first.
4. No reprocessing from reads for now; only existing count tables (repo or `$DATA`). Rat datasets stay limma-trend.
5. raw_reads_processing: `--cleanup-metadata` on outputs flagged only for the env `name:`/comment change.
6. One verified commit + push per stage.

Stages (section 9 of the report): 1 correctness fixes in shared scripts; 2 unified DEG rule + exclusion;
3 data fixes (Excel dates, aliases); 4 interpretation gates (marker QC, camera/fry, sensitivity, caveats);
5 meta revision; 6 figures/panels; 7 reproducibility; 8 new analyses.
Status: stages 0-2 done.
- Stage 1 (2026-12-14): correctness fixes in shared scripts, all 6 DE projects rerun from `prepare`
  (top_table/de_summary identical; edges halved; GSEA counts changed only through the seed, now really used);
  raw_reads_processing provenance cleaned (plain dry-run: nothing to do).
- Stage 2 (2026-12-15): unified DEG rule (`deg_criterion()`/`is_deg()` in 00_common.R; `lfc_column` in
  de_summary.tsv, read by collect_degs.R), fallback removed (`pvalue_fallback` deleted from the configs),
  SRR33247678 excluded. DEGs: GSE295281 489 (194/295), GSE178812 42 (5/37), GSE236404 0, GSE267844 0,
  GSE325554 4 (3/1), GSE216146 534 (308/226). meta_analysis rerun: 26 meta DEGs (5 up / 21 down; 23 shared
  with the previous 29), 15,233 genes. - Stage 3 (2026-12-15): `restore_excel_dates()` and `update_symbols()` in 00_common.R, used by
  01_prepare_geo.R and 01_prepare_scrna.R (`results/symbol_updates.csv`): GSE178812 23 of 27 Excel-date symbols
  restored (4 ambiguous 1-Mar/2-Mar rows dropped), 2,707 outdated symbols updated (879 among tested genes);
  GSE216146 2,249 (406 tested). GSE236404: 20 exact duplicate rows dropped before summing (14,568 genes).
  gene_map.R re-keys rat orthologs whose Compara mouse ID is in no mouse dataset (9 genes x 2 rat datasets).
  DEG counts unchanged everywhere; GSEA counts moved slightly (GSE178812 GO 285 -> 283, KEGG 25 -> 24); meta
  26 meta DEGs (same set).
- Stage 4 (2026-12-15): new rules `sample_qc` (04_sample_qc.R: marker scores of `qc.marker_sets`, mito
  fraction, PC1/PC2, cell-type fractions; Welch t + BH over sets) and `robustness` (05_robustness.R: camera on
  KEGG and GO BP with the DE design, estimated within-set correlation and fixed 0.01; sensitivity models from
  `sensitivity:` in each config). report.py: sections Sample composition QC, Correlation-aware gene-set tests,
  Sensitivity analyses, Limitations and Comparison with the original study (texts = report params in each
  Snakefile, drafted by an agent, PMIDs checked). Results: camera (estimated correlation) finds no KEGG or GO BP
  set in any project; with fixed 0.01 correlation GSE216146 49 KEGG / 324 GO BP, GSE295281 0 / 51, GSE325554
  11 / 38, GSE267844 8 / 20, GSE236404 5 / 0, GSE178812 0 / 0. Sensitivity: GSE295281 thalamic score 489 -> 5
  DEGs (1 kept); GSE178812 meningeal score 42 -> 177 (0 kept; unstable with 3 + 3); GSE216146 endothelial
  fraction 534 -> 56 (41 kept); GSE236404 mito/PC1 0 DEGs.
- Stage 5 (meta revision) DONE 2026-12-16 (WIP code 2026-12-15; final rerun of the 6 DE projects + meta on 2026-12-16,
  DE tables identical, volcano titles wrapped):
  * meta_analysis/config.yaml: inclusion criteria, GSE216146 added, `design:` per dataset, `meta:` primary rule
    (min_datasets 3, Knapp-Hartung, BH, |lfc| > 0.5, replication >= 2 studies p < 0.05, limma SE from t,
    n_perm 100). Snakefile: settings params, new rule `concordance`, meta outputs `meta_permutation.tsv`,
    `meta_lodo.tsv`, new report inputs.
  * scripts/meta/meta_random_effects.R (agent): limma SE rescaling, KNHA primary + `padj_knha`, replication,
    `max_weight`, `meta_deg_z`, vectorised REML for the permutation null and leave-one-dataset-out.
    Test (5 datasets): 0 primary meta DEGs, 7 by the z rule vs 2.2 under the null (max 4).
  * scripts/meta/concordance.R (agent, new): design table, gene-level and camera set-level Spearman between
    datasets, directional DEG overlap with BH, plots/concordance.png. Test (5 datasets): only
    GSE178812-GSE236404 positive (rho 0.35); GSE325554 slightly negative vs the others; no set consistent in
    >= 3 datasets; no directional overlap survives BH.
  * scripts/meta/report.py rewritten (design, concordance first, directional overlap, primary meta rule,
    permutation, LODO, interpretation computed from the tables); plots.py volcano/forest on the KNHA p.
  * collect_degs.R: fallback dead code removed, guard for no DEGs at all.
  * scripts/de/02_*.R: volcano title wrapped (was cut) and subtitle with up/down counts (user request).
  * meta_analysis rerun 2026-12-15 (6 datasets, results committed): 14,185 genes in >= 3 datasets; 0 primary
    meta DEGs (0 at padj_knha < 0.05); z rule 8 (vectorised 7) vs permutation null mean 4.5 (max 12); LODO 0
    primary in every case; gene-level concordance -0.16..0.35 (only GSE178812-GSE236404 clearly positive);
    0 camera sets consistent in >= 3 datasets; 1 of 60 directional overlap tests at BH < 0.05.
- Stage 6 (2026-12-16): rule `summary_panel` (06_summary_panel.R, written by an agent): one-page figure per DE
  project (PCA, volcano, heatmap, GO BP / KEGG NES, camera and composition captions), first section "Summary" of
  each report. The other proposed panels (F1-F7, P2-P4 in audit agents/figure-reviewer-*/panels.md) are deferred.
- Stage 7 (2026-12-16; prepared by an agent): pins for the 12 env files that had none (`report.yaml` of the 8
  projects; raw qc/salmon/sratools/tximport), from the built envs; `scripts/annotation_snapshots.py` + `snapshots=`
  of `Report.appendix()`: KEGG download date, OrgDb versions, STRING version/date, Compara release in every DE
  and meta report; home paths masked in the displayed sessionInfo; raw_reads_processing/logs untracked (in
  .gitignore; history not rewritten). Download rules with sha256 provenance (AUD-22) NOT applied: they add inputs
  to `prepare`, which would rerun every project and re-query STRING live; patches kept in
  multiagent-audit/audits/omics-analyses/bulk-rna-seq/2026-12-14/proposals/download_rules/. - Stage 8 (2026-12-17, three agents): (a) GSE216146 rule `celltype_de` (07_celltype_de.R; config block
  `celltype_de:`): per-cell-type pseudobulk DESeq2 ~ batch + group; DEGs Endothelial 27/24, Microglia 93/51,
  Astrocyte 21/14, Oligodendrocyte 133/98, OPC 6/0, Neuron 160/8; no composition difference survives BH
  (endothelial 7.2% -> 11.6%, BH 0.53); Vwf, Adm, Depp1, Sult1a1 rise inside endothelial cells while
  pan-endothelial markers do not (vascular signal = composition + intrinsic); Cxcl12 rise is in oligodendrocytes.
  (b) meta rule `signatures` (scripts/meta/signatures.R, data/signatures.tsv): 9 biological signatures + 2 controls,
  Hedges g per dataset, REML + Knapp-Hartung: none significant (min p 0.19, q >= 0.82). SenMayo, IFN-alpha, OXPHOS
  are the MSigDB mouse sets; microglia/astrocyte/myelin/neurogenesis lists are agent-curated subsets NOT checked
  against the papers' supplementary tables (flagged in the file and the report). (c) meta rule `power`
  (scripts/meta/power.R): median detectable |log2FC| (strict alpha, 80% power) 0.38 (GSE295281) to 1.94
  (GSE325554). Still open: deconvolution of the bulk datasets with GSE216146 as reference; verify the curated
  signature lists; panels F1-F7/P2-P4; download rules (patches in audit/proposals).
- 2026-12-17: meta_analysis/README.md dataset table rewritten (Animals, Sex, Chemo, regimen, interval from last dose
  to collection, DEGs; chemotherapy only, no MitoQ/ABT-263/GCV/edaravone; GSE267844 sex = male (derived from
  Eif2s3y/Kdm5d expression, note 4); sources quoted in the agent notes, not versioned).
  Resumed 2026-12-17 (two Sonnet agents, checked and committed):
  (1) signatures.tsv: published lists for A1/A2/pan-reactive astrocytes (Liddelow 2017 Ext. Data Fig. 12a; same genes
  as before), Oligodendrocyte_markers (renamed from Mature_oligodendrocyte_myelin; MSigDB LEIN_OLIGODENDROCYTE_MARKERS,
  78 genes) and ribosome control (MSigDB WP_CYTOPLASMIC_RIBOSOMAL_PROTEINS, 81); SenMayo/IFN-alpha/OXPHOS sources now
  name the MSigDB v2026.2.Mm set. DAM_up, Homeostatic_microglia, Neurogenesis_immature_neurons still curated and
  flagged (Keren-Shaul Table S3 returned 403; no MSigDB mouse set). Results: only Oligodendrocyte_markers p 0.038
  (g -0.33, q 0.34); the other signatures unchanged; none at q < 0.05.
  (2) rule `deconvolution` (scripts/meta/deconvolution.R, config block `deconvolution:`, env limma): NNLS
  (hand-written Lawson-Hanson, checked against KKT) of bulk expression on GSE216146 PN cell-type profiles (50
  markers/type, mRNA -> cell fractions by UMIs/cell). Validation on simulated mixtures r 0.82-0.87 (Progenitor 0.49,
  Immune 0.70 weakest). 0 of 53 treated-vs-control tests at BH < 0.05 (7 nominal); GSE295281 more neurons, fewer
  astrocytes/endothelial (nominal). Absolute fractions biased (scRNA neuron depletion): read only contrasts.
  Still open: DAM/homeostatic/neurogenesis lists (download Keren-Shaul Table S3 by hand); panels F1-F7/P2-P4;
  download rules (patches in audit/proposals).
- 2026-12-18, small fixes (AUD-34, 36, 37, 38, 40, 41): pathview `node.sum = "max.abs"` with the blue/red scale; first
  config covariate = point shape in the PCAs, all covariates annotate the heatmaps; PolyG/PolyA separated from the
  adapters in the raw QC figure; contrast and n in the DE/enrichment captions (`de_figure()` in report.py);
  sample-weights figure only with `array_weights: true`; `marker_genes.png` is a rule output only when
  `plots.marker_genes` lists genes; README for raw_reads_processing. Six DE projects rerun from `differential`: every
  table identical; meta_analysis outputs only touched (`--touch`), since all its inputs were identical.
  Run the DE projects one at a time with `--cores 1`: two in parallel exhausted the RAM and earlyoom killed R.
- 2026-12-18, AUD-22 applied (revised patches): in the five GEO projects one download rule per raw file, defined only
  while the file is missing (so `-F`/`-R` never delete raw data; `protected()` does not work for folders on the exFAT
  `$DATA` disk), and `download_provenance` -> `data/<accession>_download.tsv` (sha256). `prepare` was not rerun: its
  Snakemake metadata was cleaned in GSE178812, GSE236404, GSE267844 and GSE325554, so until it next runs Snakemake does
  not notice parameter or input-list changes of that rule there (force it with `-R prepare`).
  User rule: when the 5-hour quota falls below 15%, stop, save this file, commit and push.

## Unification of the DE scripts (completed 2026-11-14)

Goal: one set of scripts for both DE projects (`bulk_rna_seq_tximport`, `GSE178812`), stored in a
repository-level `scripts/` folder (`bulk-rna-seq/scripts/`), with every dataset-specific value in each
project's `config.yaml`. Afterwards the `raw_reads_processing` scripts move to the same folder.

### Differences found between the two DE pipelines (2026-11-14)

Data-driven differences are **not** listed (tximport vs count matrix, Ensembl IDs vs symbols, integer-count
check, duplicated-symbol removal, MitoQ group). The unified scripts follow the tximport version unless stated.

Affect results (unify to the tximport behaviour; GEO numbers may change slightly, record before/after):

1. GEO reuses `data/dds.rds` when it exists and skips filtering and `DESeq()`: stale models. Always refit.
2. `results(alpha = )`: GEO uses the default 0.1, tximport `alpha = padj` (0.05). Independent filtering changes padj.
3. apeglm-shrunken log2FC: GEO only uses it for the MA plot; tximport saves it in `top_table.csv`.
4. KEGG: GEO calls `gseKEGG` (downloads KEGG every run, results drift); tximport uses the cached
   `kegg_annotation` rule + `GSEA(TERM2GENE)`.
5. GSEA seed: GEO relies on a global `set.seed`; tximport passes `seed = TRUE`.
6. Duplicated Entrez IDs for KEGG: GEO keeps the first (highest positive stat); tximport keeps the largest |stat|.
7. Pathview: GEO hard-codes `mmu04930`; tximport uses `pathview_pathways` or the top N significant pathways.
   **Decision:** both use the 3 most significant KEGG pathways (`pathview_top_n: 3`). The single-pathway GSEA
   plots (`gsea.png`, `gsea_kegg.png`, now `geneSetID = 1`) also show the 3 most significant terms/pathways
   (`gsea_plot_top_n: 3`) instead of one arbitrary set.
8. STRING duplicates: GEO keeps the first symbol after mapping; tximport keeps the lowest padj before mapping.

Robustness (unify the code; **keep each project's current values** in its `config.yaml`):

9. Hard-coded parameters in GEO (padj 0.05, |log2FC| 0.5, filter ≥ 10 counts in 3 samples, colors,
   VEH/CHEM, STRING 12.0/700) → GEO `config.yaml` with the same values. **Decision:** cutoffs, filters and
   samples stay as they are in each project. `alpha` of `results()` = the padj cutoff (0.05) in both.
10. Empty results: GEO writes no GO table when nothing is significant and has no `length(hits) >= 2` STRING
    guard; tximport writes empty tables (`write_empty`).
11. Plot failures: GEO calls `ggsave` directly; tximport uses `save_plot()` with `tryCatch`.
12. Execution: GEO runs `Rscript` with relative paths and a `setwd()` fallback; tximport uses `script:`.
13. Volcano: GEO fixes `xlim = c(-5, 5)`; tximport lets it scale. **Decision:** no `xlim` in either
    project (EnhancedVolcano default).

Outputs and QC (unify to tximport): `de_summary.tsv` and `normalized_counts.csv` (tximport only); labelled PCA and
sample-distance heatmap (tximport only; the marker-gene plot stays optional via `plots.marker_genes`);
heatmap capped at `heatmap_max_genes`; `top_table.csv` sorted by padj; plot heights scale with the number of
GO ontologies.

Baseline before unification (to compare after each step):

| Project | Genes tested | DEGs up / down | GSEA GO / KEGG (padj < 0.05) | DEGs in STRING |
|---|---|---|---|---|
| `bulk_rna_seq_tximport` (GSE295281) | 18,767 | 262 / 408 | 1,064 / 81 | 541 |
| `GSE178812` | 15,139 | 7 / 51 | 285 / 26 | 56 |

### Planned steps (one commit per step; check results and reports before moving on)

1. ✅ **Shared report module** (done 2026-11-14). `scripts/html_report.py` at the repository root replaces the
   three copies; reports rebuilt identical (the GEO report only shows the new path in its Snakefile).
2. ✅ **GEO config** (done 2026-11-14). `analysis_from_geo_data/GSE178812/config.yaml` has the same structure as the
   tximport one, its current values and the GEO inputs (`input.geo_accession`, `counts_url`, `counts_file`,
   `series_matrix`, `geo.title_patterns`, `geo.exclude_title_pattern`). New keys in both configs:
   `gene_id_type` (`ENSEMBL` | `SYMBOL`) and `enrichment.gsea_plot_top_n`. Not read by any script yet
   (the GEO scripts switch in step 4). GEO `plots.heatmap_max_genes: 60` keeps all 58 DEGs in its heatmap;
   `marker_genes: []` (no marker plot).
3. ✅ **Shared DE scripts** (done 2026-11-14). `scripts/de/` has `00_common.R` (now with `build_coldata()`,
   `build_design()` and `gene_id_type`), `01_prepare_tximport.R`, `01_prepare_geo.R` (not run yet),
   `02_differential_expression_and_qc.R`, `03_enrichment.R` and `report.py`. `gseaplot2` shows the
   `gsea_plot_top_n` most significant sets with `pvalue_table = FALSE` (with several sets, enrichplot 1.30
   mislabels the rows of its p-value table). tximport rerun from `prepare`: all 9 result tables
   byte-identical to the baseline.
4. ✅ **Switch GEO** (done 2026-11-14). The GEO Snakefile has the same rules as tximport (`prepare` with
   `01_prepare_geo.R`, `differential`, `kegg_annotation`, `enrichment`, `report`) and runs `../scripts/de/`
   through `script:`; its env `rna-seq` has the same pinned versions as `deseq2` plus GEOquery/readxl. The old
   GEO scripts (`00_packages.R` with its hard-coded `set.seed(123)`, `01_download_and_prepare.R`, `02`, `03`,
   `report.py`) and `.pipeline/` were deleted. Seed: both projects use `seed: 123` from `config.yaml` (user
   decision: same seed in both, never hard-coded). Before → after for GEO:

   | | Before | After |
   |---|---|---|
   | Genes tested / DEGs up / down | 15,139 / 7 / 51 | identical (log2FC, p, padj equal to 1e-15; `alpha` 0.05 changed nothing) |
   | GSEA GO (padj < 0.05) | 285 (157 up / 128 down) | 292 (159 / 133): 268 shared, 17 lost, 24 new (permutation seed) |
   | GSEA KEGG (padj < 0.05) | 26 (gseKEGG online) | 29 (cached annotation + seed): all 26 kept, 3 new |
   | STRING (mapped / edges / enriched terms) | 56 / 22 / 149 | identical |
   | Pathview | `mmu04930` (fixed) | top 3: `mmu03010`, `mmu04930`, `mmu04080` |
   | New outputs | — | `de_summary.tsv`, `normalized_counts.csv`, `log2FoldChange_shrunk`, labelled PCA, sample distances |

   The marker-gene plot is skipped (placeholder image, no report section) when `plots.marker_genes` is empty.
5. ⏭️ **Shared Snakemake rules** — skipped (user decision 2026-11-14): each project keeps an independent,
   complete Snakefile, even where the rules are the same.
6. ✅ **Raw-read scripts** (done 2026-11-14). `raw_reads_processing/scripts/*` moved to `scripts/raw/`
   (`tx2gene.py`, `qc_summary.py`, `tximport.R`, `qc_plots.py`, `report.py`); the Snakefile calls
   `../scripts/raw/…`. Check: `tx2gene`, `qc_summary` and `tximport` rerun by hand into a scratch folder gave
   byte-identical tables (not through Snakemake, so `txi_gene.rds` keeps its mtime and the tximport project does
   not rerun); `qc_plots`, `session_info` and `report` force-run with identical outputs.
7. ✅ **Docs** (done 2026-11-14). Layout and script tables in this file, root README (shared scripts tree,
   GEO description), project READMEs (rule/script tables; the tximport README lists only the data-driven
   differences from the GEO project).

## Project notes

### `raw_reads_processing` (GSE295281, status 2026-11-12: count table complete)

- Goal: a complete gene × sample count table ready for DESeq2. DE is out of scope here.
- Layout: `data/samples.tsv`, `data/tx2gene.tsv`, `data/txi_gene.rds`; count/TPM/QC tables in `results/`;
  `reports/multiqc_report.html`. Envs: `qc`, `salmon`, `sratools`, `tximport`.
- Dataset: BioProject PRJNA1254109, *Mus musculus*, NextSeq 2000 paired-end, ~31–41 M pairs/sample.
  Saline (n = 6) vs AC-T (n = 5; doxorubicin + cyclophosphamide, then paclitaxel), one month after treatment.
  Not a KO/WT design. `samples.tsv` is the single source of samples (built from the ENA filereport API).
- Heavy files go to `$DATA/GSE295281/` (`sra/`, `ref/`, `qc/fastqc/`, `salmon/{run}/`). Exception: temporary
  FASTQ go to the local SSD (`fastq_scratch` in `config.yaml`, `~/scratch/GSE295281`) because the HD saturates
  with fasterq-dump; they are `temp()` and deleted after FastQC and Salmon.
- Run with `--cores 8 --resources download=3 scratch_dump=1`. Explicit targets must come **before**
  `--resources`, which consumes all following arguments.
- Download `.sra` from the NCBI AWS mirror (`https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}`),
  write to `.part`, rename only after `vdb-validate`. **Do not use ENA** (KB/s and `SSL unexpected eof`,
  tested 2026-11-12); ENA URLs/md5 stay in `samples.tsv` as reference only.
- Reference: GENCODE mouse M35 (GRCm39). Salmon index `-k 31 --gencode`, transcriptome only, **no decoys**
  (a genome-decoy index does not fit in 15 GB RAM). `salmon quant -l A --gcBias --seqBias`;
  `check_mapping_rate` fails a sample below `min_mapping_rate` (30%).
- **All samples must use the same Salmon version and index.** Do not change the Salmon env without
  requantifying every sample (an earlier pilot mixed Salmon 0.14.1 and 1.10.3 and was discarded).
- Scheduling: `threads.salmon` (6) must be lower than `--cores` (8), and `salmon_quant` has `priority: 10`;
  otherwise Salmon is never scheduled and temporary FASTQ (~25 GB/sample) pile up.
- Files inside a `directory()` output cannot be inputs of another rule: declare `quant.sf` and logs explicitly.
- Result: 11 samples, Salmon 2.11.0, mapping rate 91.6–93.5%, all ISR; 56,065 genes, 16,805 with ≥ 10 counts
  in all samples; sample log-CPM correlation 0.984–0.997. Storage on HD: SRA 27 GB, Salmon 142 MB, ref+index 437 MB.
- Per-sample timing: download ~7 min, fasterq-dump ~24 min, Salmon ~9 min, FastQC ~8 min.

### `bulk_rna_seq_tximport` (GSE295281)

- Scripts: the shared DE scripts in `../scripts/de/` (`01_prepare_tximport.R`, `02_…`, `03_…`, `report.py`).
- Input comes from `raw_reads_processing/data/` (`txi_gene.rds`, `samples.tsv`, `tx2gene.tsv`); it does not reprocess reads.
- R env: `envs/deseq2.yaml` (env `deseq2`), pinned by `envs/deseq2.linux-64.pin.txt` (copy of the `rna-seq` lock).
- Use `DESeqDataSetFromTximport` with `countsFromAbundance = "no"`. Do not round `counts_gene.tsv` for `FromMatrix`.
- Genes are identified by Ensembl ID without version; symbols are annotation only (some repeat in GENCODE).
  GSEA GO uses `keyType = "ENSEMBL"`.
- KEGG annotation is downloaded once by the `kegg_annotation` rule into `cache/kegg/` and used with
  `GSEA(TERM2GENE)`. Do not go back to `gseKEGG`: the KEGG REST API took ~10 min per MB on 2026-11-12 and
  timed out a run. Delete `cache/kegg/` to refresh. The `enrichment` step needs internet (STRING, pathview).
- Scripts use `script:` and only run through Snakemake (`00_common.R` stops otherwise).
- Cage/batch (first digit of `mouse_id`) is nested in group: do not use it as a covariate.
- SRR33247678 (Saline, mouse 300) has *Xist* ~0 (15 counts vs 14–25 k) and no Y genes. Check QC plots before
  excluding; if excluded, run and report both versions.
- Current result (2026-12-15; 5 vs 5, SRR33247678 excluded, apeglm DEG rule; 18,606 genes tested): 194 up, 295 down
  (was 262 / 408 with 11 samples and the MLE cut). DE signal tracks a punch tissue-composition axis (AUD-01).

### `GSE178812`

- Same pipeline and scripts as `bulk_rna_seq_tximport` (`../scripts/de/`, `01_prepare_geo.R` for input), configured
  by `config.yaml`. Downloads the GEO count table and series matrix into `data/` (only if missing); groups come
  from the sample titles (`geo.title_patterns`; MitoQ group excluded by `geo.exclude_title_pattern`).
- Genes are the symbols of the deposited table (`gene_id_type: SYMBOL`, `gene_id` = symbol).
- R env: `envs/rna-seq.yaml` (env `rna-seq`), pinned by `envs/rna-seq.linux-64.pin.txt`.
- Current result (2026-12-15, apeglm DEG rule; 15,139 genes tested): 5 up, 37 down (was 7 / 51 with the MLE cut).

### `analysis_from_geo_data/GSE236404` (added 2026-11-19)

- Rat (F344, male, 6 months), dentate gyrus, Ion Torrent. GEO has only a **normalized** table (non-integer,
  14.8–20.3 M per sample) and a sample sheet; raw reads in SRA (PRJNA990762). User decision: **limma-trend**
  on log2(normalized + 1) (`de.method: limma`, `trend`/`robust` true), not SRA reprocessing; **only DOX vs
  Vehicle** (the Dox + ABT-263 group is dropped by `geo.exclude_conditions`).
- Scripts: `01_prepare_geo_normalized.R` (writes `data/se_raw.rds` + `data/colData.csv`; sums the 6,102 rows
  that share an Ensembl ID → 17,910 genes) and `02_differential_expression_limma.R` (same `top_table.csv`
  columns as DESeq2: `stat` = moderated t, plus `AveExpr`, `B`; plots `pca.png` and `mean_variance.png`
  instead of `pca_vst`/dispersion/Cook's). `03_enrichment.R` and `report.py` are shared; `report.py` switches
  text/figures on `de.method` and reads `enrichment.species_name`.
- Env `limma` = `rna-seq` pins + `org.Rn.eg.db` 3.22.0. Rat annotation: `org.Rn.eg.db`, KEGG `rno`, STRING 10116.
- Result (2026-11-19, 14,569 genes): no gene at padj < 0.05 (min 0.16), PCA does not separate groups →
  fallback **169 DEGs at p < 0.01** (49 up / 120 down; ~146 expected by chance); STRING 163 mapped, 42 edges (84 before the 2026-12-14 duplicate-edge fix).
  GSEA: 293 GO (105 up / 188 down), 27 KEGG (4 / 23); ribosome and OXPHOS down, splicing up in DOX.
  The paper used nominal p < 0.05.
- `arrayWeights` (`de.array_weights`) tested and turned **off** (user decision): weights 0.38–3.47 followed
  PC1 (a hidden factor, not the group) and gave 2,974 padj < 0.05 genes with half the genes at p < 0.1.
- Shared-script changes made for it: KEGG name suffix regex is species-agnostic (checked identical on all 369
  mouse names). After all changes (regex, fallback rule) GSE178812 and bulk_rna_seq_tximport were rerun from
  `differential`: every table and plot identical except `de_summary.tsv` (new columns) and the tximport
  volcano (two ggrepel label positions).

### `meta_analysis` (added 2026-11-19)

- Reads `results/top_table.csv` + `results/de_summary.tsv` of the three DE projects (paths in `config.yaml`);
  no refit. DEG rule per dataset comes from `de_summary.tsv`; `collect_degs.R` stops if counts differ.
  Rerun it after any DE project changes.
- `results/all_degs.csv`: one row per gene × dataset (user request: a gene DEG in two datasets gets two rows),
  with SYMBOL/ENTREZID/ENSEMBL (missing IDs from the OrgDb, several joined by `;`), log2FC, stat, p, padj,
  `n_datasets`/`datasets` (matched by upper-case symbol across mouse/rat).
- Env `limma` (copy of GSE236404's, has org.Mm + org.Rn) and `report`. `collect_degs.R` writes `sessionInfo.txt`.
- Result (2026-11-19, symbol matching, superseded by meta step 1 below): 897 rows, 875 genes; 22 DEGs in two
  datasets, none in all three (15 same direction, 7 opposite). Pairwise hypergeometric: GSE295281–GSE178812 4 shared (1.9 expected, p 0.12);
  GSE295281–GSE236404 13 (4.5, p 6e-4); GSE178812–GSE236404 5 (0.5, p 1.3e-4).
- Pushed in 4b0b287 (2026-11-19).

### Meta-analysis plan (started 2026-11-19; one commit per step)

New rules in `meta_analysis/`, reading only the existing DE tables (no refit). Do not merge expression
matrices with ComBat (study ≡ species/platform).

Baseline (symbol matching, before step 1): 897 rows / 875 genes in `all_degs.csv`; 22 genes DEG in two
datasets (15 same / 7 opposite direction), none in three. Pairwise (tested in both / shared / expected / p):
GSE295281–GSE178812 13,972 / 4 / 1.9 / 0.12; GSE295281–GSE236404 12,169 / 13 / 4.5 / 6e-4;
GSE178812–GSE236404 11,627 / 5 / 0.5 / 1.3e-4.

1. ✅ **1:1 mouse–rat orthologs** (done 2026-11-19). Source: Ensembl Compara **release 104** homology TSVs,
   because the GSE236404 rat IDs are Ensembl 104 (rn6) (in Compara 112 only 11,944 of its 14,569 tested genes
   exist). Each species pair is stored in one file only: mouse–rat pairs are in the **`mus_musculus`** files
   (`protein_default` 157 MB + `ncrna_default` 20 MB), not the rat ones. Ensembl BioMart did not answer
   (2026-11-19: archive 500, www "Method Not Allowed"), so no biomaRt. Rule `orthologs` downloads once into
   `cache/compara/<species>/`; rule `gene_map` (`scripts/meta/gene_map.R`) writes `results/gene_map.csv`:
   every tested gene with `key` = mouse Ensembl ID, `key_symbol`, `map_status`. GSE178812 symbols →
   Ensembl via org.Mm SYMBOL, then ALIAS for outdated symbols (845 genes, e.g. Ctgf→Ccn2, Park2→Prkn),
   unique only; an alias whose key is already a current symbol in the dataset is dropped. Rat: 12,166 of
   14,569 have a 1:1 ortholog (1,131 only 1:n/n:m, 1,272 none). `collect_degs` / `plots` / `report` use the
   key (new `key`, `key_symbol` columns in `all_degs.csv`). Result vs baseline: same 897 rows and the same
   22 shared genes, but *Ccn2* (*Ctgf* in GSE178812) is now a DEG in **all three** (up, down, up);
   14 same / 8 opposite direction. Pairwise (tested in both / shared / expected / p): GSE295281–GSE178812
   14,641 / 5 / 1.9 / 0.039; GSE295281–GSE236404 11,887 / 13 / 4.6 / 6e-4; GSE178812–GSE236404
   11,697 / 6 / 0.5 / 1.3e-5. 11,670 keys are tested in all three datasets. Pushed in cb20a69.
2. ✅ **Random-effects meta-analysis per gene** (done 2026-11-19). Rule `meta_random_effects`
   (`scripts/meta/meta_random_effects.R`, new env `metafor` = r-base 4.5.3 + metafor 5.0-1, pinned) →
   `results/meta_random_effects.csv`; config `meta:` (REML, `min_datasets: 2`, padj 0.05, lfc 0.5,
   `forest_top_n: 20`). `rma(yi = log2FC, sei = lfcSE)`, z test, BH over genes; columns: Knapp-Hartung p,
   τ², I², Q, `n_same_sign`, leave-one-out (`loo_max_pvalue`, `loo_sign_flip`; also for k = 2, where it is
   the p of the weaker dataset alone: added because several k = 2 meta DEGs are driven by GSE295281, e.g.
   Six3), per-dataset log2FC/SE, `deg_in`. DESeq2 genes with pvalue NA are dropped from that dataset.
   Plots `meta_volcano.png`, `meta_forest.png`. `html_report.appendix(session_file=)` now also takes a list
   (single file renders as before). Runtime ~8 min; 14 fits warn "Fisher scoring … local maximum, τ² = 0"
   (benign). Pinned-env rerun gave a byte-identical table. Pushed in 5795c25.
   Result: 14,877 genes (3,214 in 2, 11,663 in 3 datasets); **35 meta DEGs (5 up / 30 down)**, 392 at
   padj < 0.05 any effect; all 35 same sign in every dataset, 1 with I² > 50%; 7 are DEGs in no project
   (P4ha3, Arhgef33, Spp1, Rtp4, Cdh1, Emp3, Ecel1); 15 robust to leave-one-out (9 of 14 with k = 3:
   Slc17a6, Tmie, Prkg2, Btbd17, Tnc, Klk6, P4ha3, Slc13a3, Opn3); 15 with Knapp-Hartung p < 0.05.
   Ccn2 (DEG in all three, opposite signs) is not significant (I² 93%).
**Interlude — new GEO datasets** ✅ (done 2026-11-19; user request: analyse them, then redo the meta-analysis
with every GEO project + GSE295281; ignore `bulk_rna_seq_systemic/` and `meta_analysis_systemic/` for now):

- **GSE267844** (rat hippocampus, docetaxel DTX vs saline NC, n = 3 + 3; DTX + edaravone group dropped).
  GEO has only an FPKM `.xlsx` (24,858 rn6-era Ensembl rat genes; 14,548 of the 14,569 GSE236404 genes
  present, so Compara 104 works). User decision: **limma-trend on log2(FPKM + 1)**. Shared-script changes:
  `01_prepare_geo_normalized.R` reads `.xlsx` and builds samples from the table columns
  (`input.sample_column_prefix`, `geo.sample_patterns`) when there is no sample sheet; `input.value_name`
  ("FPKM"; default "normalized counts") labels the limma plots and report. Filter FPKM ≥ 1 in ≥ 3 samples.
  Result: 13,869 genes, no signal (PCA mixes groups, min padj 0.94, p < 0.01: 86 vs ~139 expected) →
  65 exploratory DEGs (31 up / 34 down). GSEA: 689 GO (71 up / 618 down), 46 KEGG (6 / 40): integrin, focal
  adhesion, ECM down; spliceosome, proteasome, cell cycle up. The paper's genes (Dbh, Fgb, Muc6, Tnfrsf9) are
  not reproduced.
- **GSE325554** (mouse p16-3MR, Visium, coronal hemisections at different levels; Ctrl vs PTX, n = 2 + 2; ABT and
  GCV senolytic groups dropped). User decision: **hippocampus pseudobulk** → DESeq2. Raw Space Ranger files
  moved to `$DATA/GSE325554/GSE325554_RAW` (371 MB). New `01_prepare_visium.R`: marker score (Prox1, C1ql2,
  Dsp, Spink8, Fibcd1, Zbtb20, Hpca; mean z per section) > 0.75, connected components ≥ 10 spots on the hex
  grid (largest-only cut real pieces: Ctrl1, GCV1 have two), + 1 ring; `plots/region_spots.png` checks it.
  123–205 spots / 0.7–4.2 M UMIs per section. **Ctrl1 is weak** (median 2.6 k UMI/spot vs 11–17 k) and
  alone on PC1 (71%). Result: 11,632 genes, 4 DEGs at padj (Tac2, Hbb-bs, Hbb-bt up; Phyhip down: blood /
  neighbouring tissue, not convincing); GSEA 362 GO, 44 KEGG (ribosome, OXPHOS up; synapse/dendrite down).
  Exploratory. `report.py` gained optional params `input_table`/`input_figure` (+ captions).
- **`03_enrichment.R` fix** (found on GSE267844): `emapplot` failed with "subscript out of bounds" because
  `pairwise_termsim()` on the whole GO object covers only the top 200 terms; now computed per ontology, and the
  ridge/cnet/ema lists are built inside `save_plot()` so a failing plot is logged, not fatal. The three older DE
  projects were rerun from `prepare`: every table and plot identical except the volcano (ggrepel labels);
  reports differ only in the displayed code.
- **Meta-analysis with 5 datasets** (`meta_analysis/config.yaml` gained `treatment` per dataset; report text
  now generated from config). gene_map: GSE267844 11,377 / 13,869 with a 1:1 key; 9,684 keys in all five.
  DEG table 966 rows; 24 genes DEG in > 1 dataset (23 in 2, 1 in 3), none in all 5; the new datasets share
  almost no DEGs (GSE236404–GSE267844: 2, p 0.05). Random effects: 15,254 genes (k = 2: 1,983, 3: 2,113,
  4: 1,476, 5: 9,682); **29 meta DEGs** (8 up / 21 down; was 35 with three datasets: 23 kept, 12 lost incl.
  Slc17a6 (padj 0.36), Btbd17, Opn3, P4ha3; 6 new, mostly k = 2 GSE295281 + GSE325554 with tiny GSE325554
  weight, e.g. Shox2 with opposite signs). Leave-one-out robust: 8 (Prkg2, Tnc, Tmie at k ≥ 4; Gabrq,
  Arhgef33, Adamts12, Dgkk, Frmd7). Run time ~10 min.
- Commits 0ac40ec (GSE267844), af63a63 (GSE325554), 13ad9f6 (meta rerun); pushed 2026-11-19.

### `analysis_from_geo_data/GSE216146` (added 2026-11-21)

- Mouse hippocampus scRNA-seq (10x, Cell Ranger 5, mm10), female C57BL/6J 9 weeks, day 22. Four groups n = 3:
  PN/PS/CN/CS = PBS or cisplatin, no stim or 40 Hz GENUS. User decisions: **CN vs PN only** (labels CIS/PBS),
  **whole-tissue pseudobulk without choroid plexus and ependymal cells** (`scrna.exclude_cell_types`; choroid
  plexus 2–38% of cells per sample), **`covariates: [batch]`** (D20 = replicate 1, one mouse; D21 =
  replicates 2–3, two mice pooled; every group in both batches).
- GEO files moved from `$DATA/` root into `$DATA/GSE216146/`. The `.mtx` is cells × genes with field type
  `unsigned-integer`, which `Matrix::readMM` rejects: `01_prepare_scrna.R` reads the triplets with readr. No
  barcode file: row order = cell table, checked by correlation of detected genes with `n_genes_by_counts`.
  Genes are symbols (`gene_id_type: SYMBOL`; 134 scanpy `-1` duplicate symbols in the gene list, kept as is; outdated symbols updated through unique aliases since 2026-12-15).
- Result (2026-11-21): 14,789 genes, **723 DEGs (413 up / 310 down)** (2026-12-15 with the apeglm DEG rule: 534, 308 / 226), 1,329 padj < 0.05; GSEA 1,528 GO,
  133 KEGG (vascular/angiogenesis, ribosome up; synapse down). Endothelial share higher in CIS (composition);
  *Ttr*/*Folr1* still up (ambient RNA from CN2). Not yet in `meta_analysis`.

Remaining meta-analysis steps (next session starts at step 3; all work so far is pushed, GSE216146 in 4b1b401).
The raw GEO files of the future systemic projects were moved on 2026-11-21 from `bulk_rna_seq_systemic/` to
`$DATA/GSE27422/GSE27422_RAW` (30 `.gpr.gz` microarray files) and `$DATA/GSE260661/GSE260661_RAW` (16 files);
the folder was removed (it had no code).

3. **Sensitivity**: directional Stouffer (signed z from p and sign) or RankProd.
4. **Pairwise concordance**: Spearman of the statistics + RRHO2.
5. **GSEA on the meta z** (GO/KEGG, mouse), compared with the per-dataset GSEA.
