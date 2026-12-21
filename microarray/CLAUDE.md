# Microarray repository

> Folder of `~/github/omics-analyses` since 2026-12-18 (before: its own repository). Older notes below may use the former paths: the scripts
> are now in `scripts/<role>/` at the repository root. Repository-wide notes: `CLAUDE.md` at the root.

Snakemake + R workflows for differential expression of public GEO **microarray** datasets on chemotherapy
effects. Same conventions as `~/github/bulk-rna-seq/CLAUDE.md` and `~/github/micro-rna-seq/CLAUDE.md`: read
them for anything not covered here. Own git repository at `~/github/microarray` (remote `git@github.com:arlindomatias/microarray.git`); created
2026-11-21 in `~/github/projects/microarray` and moved out before the first commit (never tracked there).

| Project | Dataset | Role |
|---|---|---|
| `GSE27422/` | GSE27422 | Mouse PBL, untreated vs 1/2/5 days after cyclophosphamide; GenePix two-colour, common reference; limma |

## Standard project layout (mandatory, same as bulk-rna-seq)

| Folder | Contents | Not allowed |
|---|---|---|
| `data/` | GEO SOFT, `colData.csv`, probe annotation, GEO values, `*.rds` | Raw arrays (go to `$DATA/<dataset>/`) |
| `results/` | Tables only (`.csv`/`.tsv`) | Plots, HTML, R objects |
| `plots/` | All figures (`.png`; pathview maps in `plots/pathview/`) | Tables |
| `envs/` | `envs/<name>.yaml` with `name: <name>` + `<name>.linux-64.pin.txt` | |
| `reports/` | `report.html` + `sessionInfo.txt` | |

Shared scripts (`scripts/`): `html_report.py` (**copy of bulk-rna-seq's, keep identical**) and
`microarray/` (`00_common.R`, `01_prepare_genepix.R`, `02_differential_expression.R`, `03_enrichment.R`,
`report.py`). A new technology (e.g. Affymetrix) gets its own `01_prepare_<source>.R`.

Rules inherited from bulk-rna-seq: dataset values only in `config.yaml`; scripts run only through Snakemake
(`script:`); every rule has a `log:`; figure code wrapped in `# <figure name="<plot stem>">` / `# </figure>`;
reports end with `Report.appendix()` and compute every number from the tables; `*.rds`, `CLAUDE*`, `logs/`,
`cache/`, `.snakemake/`, `*.tar`, `*.gpr*` are git-ignored; all text in files in English.

Env `microarray` = the bulk-rna-seq `rna-seq` pin (GSE178812) renamed; it already has limma, statmod,
clusterProfiler, STRINGdb, pathview, org.Mm.eg.db.

## Running

```bash
conda activate genomic-variants     # Snakemake 9
cd GSE27422
snakemake -n --use-conda
snakemake --use-conda --cores 2     # ~5 min after the env exists
```

## Technical notes (two-colour limma)

- `AnnotationDbi` masks `dplyr::select`: always write `dplyr::select` in these scripts.
- `lmFit()` on a matrix ignores annotation and sets `Amean` = mean of M: `02` sets `fit$genes` (one row per
  probe) and `fit$Amean` (probe-level A) by hand. Duplicate spots are reordered to be adjacent
  (`ndups = 2, spacing = 1`).
- Residual SD falls strongly with A (r = −0.66), so `de.trend: true` (limma-trend on A). Without it prior df was
  2.1; with it 7.9.
- `dplyr::summarise()` replaces a column as soon as it is assigned: compute partner columns before overwriting.

## Project notes

### `GSE27422` (added 2026-11-21)

- Moschella F et al., Cancer Res 2011;71:3528–39, PMID 21444678, doi:10.1158/0008-5472.CAN-10-4523. Part of
  SuperSeries GSE27440 (bone marrow and spleen series not analysed yet).
- **30 GSMs = 15 slides**: `_a`/`_b` GSMs share one identical `.gpr` (verified 15/15); they are the two
  duplicate spots, not hybridizations. Day 5 has 3 slides. `input.keep_suffix: a`.
- GPL13209 (MICROCRIBI 13K, Operon v1.1): `.gpr` ID = platform Description. 1,696 empty spots (ID "") set
  the intensity filter; 13 `*_alignement_grids` IDs ×32 are controls. Annotation: 10,173 RefSeq + 751
  gene-name matches.
- The raw tar the user downloaded into `GSE27422/` (96 MB) was identical to `$DATA/GSE27422/GSE27422_RAW`
  (all 30 files compared) and was deleted 2026-11-21; the raw arrays live only under `$DATA`.
- Result (2026-11-21): 10,326 probes; DE (FDR < 0.05, |log2FC| > 1) D1 65/29, D2 30/122, D5 9/21 up/down;
  F-test 1,905. GSEA: D1 0 GO / 2 KEGG, D2 0 / 0, D5 22 / 3 (NK cytotoxicity, antigen presentation down).
  STRING D1: 93 mapped, 42 edges. GEO VALUE agreement r 0.89–0.97.
- Open question for the user: GSEA is weak at D1/D2; over-representation of the DE genes or a lower |log2FC|
  cutoff (0.5, as in bulk-rna-seq) are options not yet applied.
