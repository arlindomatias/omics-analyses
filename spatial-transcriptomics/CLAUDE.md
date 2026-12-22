# Spatial transcriptomics repository

> Folder of `~/github/omics-analyses` since 2026-12-18 (before: its own repository). Older notes below may use the former paths: the scripts
> are now in `scripts/<role>/` at the repository root. Repository-wide notes: `CLAUDE.md` at the root.

GitHub repository: `arlindomatias/spatial-transcriptomics` (local folder `~/github/spatial-transcriptomics`).

Snakemake + Python workflows for spatial transcriptomics (10x Visium) of public GEO datasets on
chemotherapy-induced cognitive impairment ("chemobrain"). Companion of the `bulk-rna-seq` repository
(`../bulk-rna-seq`), with the same layout and conventions. The root `README.md` describes the projects.

| Project | Dataset | Role |
|---|---|---|
| `GSE325554/` | GSE325554 | Mouse brain Visium, paclitaxel (PTX) vs vehicle (Ctrl): QC → domains → spatial statistics → signatures → niches/hotspots → spot-level DE per domain → GSEA |

Scope of GSE325554: **only PTX vs Ctrl**. The PTX + ABT263 and PTX + ganciclovir sections are excluded in
`config.yaml` (`groups.exclude`) and must not enter any step. The analysis is **spatial, at spot level, not
pseudobulk** (the pseudobulk version lives in `bulk-rna-seq/analysis_from_geo_data/GSE325554`).

## Standard project layout (mandatory)

Every project folder has the folders below (minimum; `logs/`, `cache/` etc. are allowed). Scripts are **not**
inside the projects: they live in the repository-level `scripts/` folder.

| Folder | Contents | Not allowed |
|---|---|---|
| `data/` | Intermediate objects (`*.h5ad`, per-spot tables), small inputs | Heavy raw files (see `$DATA`) |
| `results/` | Final results as **tables only** (`.csv`/`.tsv`) | Plots, images, HTML, h5ad |
| `plots/` | All figures (`.png`, `.pdf`, `.svg`) | Tables |
| `envs/` | Conda environment files (+ their `*.linux-64.pin.txt` locks) | |
| `reports/` | `report.html` (self-contained HTML report of the whole pipeline) and `sessionInfo.txt` | |

Shared scripts (repository-level `scripts/`):

| Path | Contents |
|---|---|
| `scripts/html_report.py` | HTML report builder (`Report`, `appendix()`, code folding); same module as in `bulk-rna-seq` |
| `scripts/visium/` | `common.py` (config/log setup, spatial panels, GMT reader), `01_load.py`, `02_qc.py`, `03_cluster.py`, `04_spatial_stats.py`, `05_signatures.py`, `06_spatial_de.py`, `07_niches_hotspots.py`, `08_enrichment.py`, `report.py` |

- Snakefiles call them with paths relative to the project (`../scripts/visium/…`). Each project keeps its own
  complete Snakefile.
- The scripts must stay dataset-agnostic: anything that differs between datasets (groups, QC cutoffs,
  clustering, region markers and overrides, signatures, DE rules, gene sets) goes in `config.yaml`.

Rules:

- **Heavy files never go into the repository**: Space Ranger matrices, images, FASTQ, BAM. They live under
  `$DATA/<dataset>/` (`$DATA=/path/to/datasets`); read the path from the environment, never hard-code it.
- **Environment files are named after the environment they create**: `envs/<name>.yaml` contains
  `name: <name>`; lock file `envs/<name>.linux-64.pin.txt` (Snakemake builds from the pin when it exists).
  Update the `.yaml` and the pin together (`conda list --explicit -p <env> > envs/<name>.linux-64.pin.txt`).
- Downloaded annotation (MSigDB GMT files) goes to `cache/`. `sessionInfo.txt` goes to `reports/`.
- Empty required folders keep a `.gitkeep`.
- Every rule has a `log:` under `logs/`; new steps are rules, not scripts run by hand.
- Reports are built in Python by the `report` rule (env `report`): `scripts/visium/report.py` reads `plots/`
  and `results/`, explains each step in prose, shows numbers computed from the tables (never hard-coded) and
  ends with `Report.appendix()`. Project-specific text goes in the rule `params`.
- **Figure code in reports:** wrap the code of each plot in `# <figure name="<plot file stem>">` /
  `# </figure>`; keep the markers when editing plot code and add them to every new plot.
- Reports are published with GitHub Pages (branch `main`, root, `.nojekyll`):
  `https://arlindomatias.github.io/spatial-transcriptomics/<project>/reports/report.html`. Commit the rebuilt
  `report.html` together with the results it describes.
- `*.h5ad` and `logs/` are git-ignored; tables, plots and `CLAUDE.md` are versioned.
- All text written to files is in English.

Analysis decisions in GSE325554 (keep unless the user asks otherwise):

- QC cutoffs are low (200 UMIs / 150 genes) because white-matter spots have few UMIs; 500 removed the fiber tracts.
- Domains: Leiden clusters labelled by region marker scores; clusters whose top markers are mostly `mt-` genes
  are "Low quality" and excluded; manual fixes in `domains.override` (cluster ids depend on the seed/params:
  check `plots/clusters_spatial.png` after any change to QC or clustering).
- Spot-level DE: depth equalization (binomial downsampling to the shallowest section's median depth) is needed;
  without it the deeper PTX sections gave mostly up-regulated genes. Mitochondrial, ribosomal, haemoglobin and
  technical transcripts are excluded from the test. A DEG must be consistent in all four PTX–Ctrl section pairs.

## Running

```bash
conda activate genomic-variants     # Snakemake 9
cd GSE325554
snakemake -n --use-conda            # dry-run: always run after editing a Snakefile/config
snakemake --use-conda --cores 4
```

- Snakemake does not rerun a step when only `config.yaml` changes: use `-R <rule>`.
- Machine: 15 GB RAM; the whole GSE325554 pipeline takes ~15 min (GSEA is the slowest step).
