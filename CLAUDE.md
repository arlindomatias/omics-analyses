# omics-analyses

Public analyses of the side effects of chemotherapy, one folder per data type. Working notes (versioned, like every `CLAUDE.md`).

| Folder | Projects | Notes |
|---|---|---|
| `bulk-rna-seq/` | `raw_reads_processing`, `bulk_rna_seq_tximport`, `analysis_from_geo_data/GSE*`, `meta_analysis` | `bulk-rna-seq/CLAUDE.md` (also the reference for layout, reports and DE rules) |
| `proteomics/` | one project at this level | `proteomics/CLAUDE.md` |
| `micro-rna-seq/` | `GSE260661` | `micro-rna-seq/CLAUDE.md` |
| `microarray/` | `GSE27422` | `microarray/CLAUDE.md` |
| `spatial-transcriptomics/` | `GSE325554` | `spatial-transcriptomics/CLAUDE.md` |
| `single-cell-rna-seq/` | `single_cell_notebook` (notebooks, self-contained, no pipeline; standardized 2026-12-18) | `single_cell_notebook/CLAUDE.md` |
| `scripts/` | `de`, `raw`, `meta`, `proteomics`, `mirna`, `microarray`, `visium`, `html_report.py`, `annotation_snapshots.py` | shared, dataset-agnostic |

- **Read the CLAUDE.md of the folder before working in it.**
- The meta-analysis uses only the bulk and pseudobulk projects (user decision 2026-12-18).
- A change in `scripts/html_report.py` affects the reports of every folder.
- Audits are in `~/github/multiagent-audit/audits/omics-analyses/`.
- Run one project at a time with `--cores 1` (RAM).
- 2026-12-18: locks added for the `report` environment of micro-rna-seq, microarray and spatial (exported from the installed environments).
- 2026-12-29: one `report` environment for the 12 pipelines, `scripts/envs/report.yaml` with its lock. It replaced the 12 copies in `envs/`.
  It also runs `plots` of `meta_analysis` and `qc_plots` of `raw_reads_processing`. All tables and figures stayed byte-identical.
- 2026-12-29: one R environment, `scripts/envs/bulk-de.yaml`, for the six bulk DE projects, `meta_analysis` and `microarray`.
  It replaced `rna-seq`, `deseq2`, `microarray` and `limma`. Their locks had the same versions, so no analysis was rerun.
- 2026-12-29: `mirna` and `proteomics` moved to `bulk-de` and their analyses were rerun (user decision).
  limma went from 3.68.5 to 3.66.0, edgeR from 4.10.7 to 4.8.2. `bulk-de` gained only edgeR and multiMiR.
  All proteomics tables stayed identical. The miRNA results changed slightly: see `micro-rna-seq/CLAUDE.md`.
- 2026-12-29: all pipelines install their environments in `.snakemake/conda` of the repository root (`profiles/default/config.yaml` of each project).
  The folder path is part of the environment hash. If it changes, Snakemake schedules every analysis again.
  In that case, check with `snakemake -n` that this is the only reason, then run `snakemake --touch --use-conda --cores 1` once.
  Touch the projects one at a time and `meta_analysis` last, because it reads the results of the others.
  Reports take the STRING date from `logs/enrichment.log`, because `--touch` changes the date of the results.

## Migration to `omics-analyses` (finished on 2026-12-18)

`bulk-rna-seq` is renamed to `omics-analyses` and receives five other repositories. **No analysis is rerun**: only paths,
links and HTML reports change.

Target layout:

```
omics-analyses/
├── bulk-rna-seq/             raw_reads_processing, bulk_rna_seq_tximport, analysis_from_geo_data/, meta_analysis
├── proteomics/               (one project at this level; `env/` becomes `envs/`)
├── micro-rna-seq/GSE260661/
├── microarray/GSE27422/
├── spatial-transcriptomics/GSE325554/
├── single-cell-rna-seq/single_cell_notebook/
└── scripts/                  de, raw, meta, proteomics, mirna, microarray, visium, html_report.py (one shared copy)
```

User decisions (2026-12-18):

1. The bulk projects go into their own subfolder `bulk-rna-seq/`.
2. `single-cell-rna-seq` enters **as it is** (notebooks, own `.gitignore`, because it ignores `results/`). Its structure is
   standardized later, as a separate task.
3. The five old GitHub repositories (`proteomics`, `micro-rna-seq`, `microarray`, `spatial-transcriptomics`,
   `single-cell-rna-seq`) are **deleted** at the end, not archived.
4. The `audit/` folders move to the `multiagent-audit` repository, `audits/omics-analyses/<project>/<date>/`.
5. **None of the added projects enters the meta-analysis.** `meta_analysis/config.yaml` lists its datasets one by one: do not add
   proteomics, miRNA, microarray, spatial or single-cell projects to it. (GSE325554 and GSE216146 are already there through
   their bulk pseudobulk projects; the spatial and single-cell versions are separate analyses.)

| Stage | Content | Check | Status |
|---|---|---|---|
| 0 | Commit and push pending work in `proteomics` (new analysis) and `multiagent-audit` (agent names, audits) | Clean repositories | **done 2026-12-18** |
| 1 | Backup of the six repositories (git bundle + untracked files that matter) and checksums of tables and figures | Test restore | **done 2026-12-18** |
| 2 | Rehearsal of stages 3 to 5 on a copy | No error, checksums equal | **done 2026-12-18** |
| 3 | Move the bulk projects to the subfolder; import the five repositories with history (`git filter-repo` on clones, without the old `CLAUDE.md` of proteomics) | Checksums equal | **done 2026-12-18** |
| 4 | Update paths, `env/` -> `envs/`, single `html_report.py` | `snakemake -n`: no analysis scheduled | **done 2026-12-18** |
| 5 | Rebuild only the reports (mask `/home/...` paths); new root README; one `CLAUDE.md` | Same numbers | **done 2026-12-18** |
| 6 | Rename on GitHub; push `~/github/omics-analyses` | 12 online reports identical to the local files | **done 2026-12-18** |
| 7 | Update the links in the site, profile, READMEs, global CLAUDE.md and memory map. **No redirects** (user decision: old links may simply not exist) | 40 links tested, 0 failing | **done 2026-12-18** |
| 8 | Delete the five old repositories on GitHub and the six old local folders | Backups verified right before | **done 2026-12-18** |

Points to watch:

- **Old report links** of `bulk-rna-seq` return 404 by decision of the user (2026-12-18): no redirect pages.
- Never create a new repository called `bulk-rna-seq`: it would end GitHub's redirect.
- **Snakemake** sees new paths as changes. Use `--touch` after checking the dry-run. `raw_reads_processing` has outputs on
  `$DATA`: check what `--touch` would reach there first, and never delete or rebuild those files.
- **Conda environments** in `.snakemake/conda` depend on the path: they are rebuilt when a rule next runs.
- Run one project at a time with `--cores 1` (earlyoom kills R when the RAM runs out).
- Imported commits get new hashes. The hashes cited in the proteomics audit (`a5f4aa4`, `07e2e2a`, `43c1519`) need an
  old -> new table, because the old repository will not exist.
- References to update in stage 7: `arlindomatias.github.io/index.html`, `arlindomatias/README.md`, `projects/README.md`,
  `microbiome/README.md`, `multiagent-audit/README.md`, `phylogenetic-analysis/CLAUDE.md` and `herpesviridae/CLAUDE.md`,
  `~/.claude/CLAUDE.md` (reference implementation), and the Obsidian note "Repositórios de Transcriptômica".

Notes from stages 1 to 5 (2026-12-18):

- Backup: `~/backup-omics-migration-2026-12-18/` (bundle, untracked files without conda environments, checksums; every bundle restored
  and verified). It is the only copy of the old repositories: the user decides when to delete it.
- The new repository was built in a new folder, `~/github/omics-analyses`. The six original folders were only read.
- Run records (`.snakemake/metadata`): script paths were updated, and the environment hash was recomputed, because Snakemake includes the
  folder path in it. It was changed only where the old value matched. File times were restored. So the dry-runs schedule no analysis.
- Conda environments were not moved: Snakemake builds each one when a rule needs it. **Never create conda environments in parallel**: on
  2026-12-18 that emptied two files of the package cache, one of them the certificates used by 51 environments (restored, SHA-256 checked).
- Old -> new commit hashes: `multiagent-audit/audits/omics-analyses/COMMITS.md`.

