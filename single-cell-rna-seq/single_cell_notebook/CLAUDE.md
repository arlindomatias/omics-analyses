# CLAUDE.md

Structure: notebook (self-contained, no pipeline; user rule 2026-12-18)

> Folder of `~/github/omics-analyses` since 2026-12-18 (before: its own repository `single-cell-rna-seq`, deleted).
> Standardized on 2026-12-18 with `/repo-standardize`, without running any notebook: see "Standardization" below.
> Repository-wide notes: `CLAUDE.md` at the root.

## Project overview
Single-cell RNA-seq analysis of GSE216146 ("chemo brain", mouse): chemotherapy (`pathology == 'CN'`)
vs control (`pathology == 'PN'`) brain samples, analysed with Scanpy.

Location: `~/github/omics-analyses/single-cell-rna-seq/single_cell_notebook`. All paths below are relative to this folder.
Origin: `~/github/projects/single_cell_rna_seq`, removed from `projects` in commit `d52e1e5` (2026-11-13).
Renamed from `single_cell_cisp/` to `single_cell_notebook/` on 2026-11-13 (root README updated).

Current state (2026-11-13): all ten notebooks exist and run headless top to bottom: `01_qc` (~30 s),
`02_integration_clustering` (~80 s), `03_annotation` (~45 s), `04_composition` (~20 s), `05_pseudobulk_de` (~2.5 min),
`06_enrichment` (~4.5 min), `07_senescence` (~45 s), `08_cell_communication` (~2 min), `09_pseudotime` (~45 s) and
`10_velocity` (~60 s, **kernel `velocity`**), plus `config.yaml` and `scripts/sc_utils.py`. Committed with cleared outputs as `43592e9` and merged (fast-forward) into `main`, pushed 2026-11-13.
Since 2026-11-13 (user decision) the analysis starts from the GEO counts files (`.mtx` + genes + cell metadata),
not from the processed h5ad. After the switch, 01 and 02 were rerun and their result tables are byte-identical.

## How the analysis is run: interactive Jupyter notebooks
The analysis is heavy (large h5ad, 15 GB RAM), so it is run **interactively in Jupyter notebooks**, not as a
Snakemake workflow. Do not create a Snakefile or batch runners; the notebooks are the single source of truth.
- Start Jupyter: `conda activate single-cell && jupyter lab` (from `single_cell_notebook/`), kernel **`single-cell`**.
- The analysis is split into numbered notebooks. Each one reads the checkpoint h5ad of the previous step and
  writes its own, so a step can be rerun without repeating the expensive ones before it:
  1. `01_qc.ipynb`: build the AnnData from the counts files (mtx + genes + cell metadata), select samples,
     per-sample QC + doublet removal, normalization -> `data/01_qc.h5ad`
  2. `02_integration_clustering.ipynb`: HVG, PCA, Harmony, neighbors, Leiden, UMAP -> `data/02_integrated.h5ad`
  3. `03_annotation.ipynb`: CellTypist + marker genes, cluster labels -> `data/03_annotated.h5ad`
  4. `04_composition.ipynb`: cell-type frequencies per sample, chemo vs control
  5. `05_pseudobulk_de.ipynb`: pseudobulk per biosample x cell_type, PyDESeq2 (`~ batch + condition`),
     one volcano plot per cell type -> `results/de/*.tsv`
  6. `06_enrichment.ipynb`: gseapy prerank on the DE results with GO/KEGG **and SenMayo** -> `results/enrichment/*.tsv`
  7. `07_senescence.ipynb`: per-cell senescence scores (SenePy hubs + SenMayo score), tested per sample
     -> `results/07_senescence_scores.tsv.gz` + tables
  8. `08_cell_communication.ipynb`: ligand-receptor inference with LIANA+ (incl. its CellChat method), chemo vs
     control -> `results/communication/`
  9. `09_pseudotime.ipynb`: PAGA + diffusion pseudotime on newly formed -> mature oligodendrocytes, chemo vs control;
     exports the lineage with the authors' spliced/unspliced layers -> `data/09_lineage_velocity_input.h5ad`
  10. `10_velocity.ipynb` (**kernel `velocity`**, env `envs/velocity.yaml`): scVelo stochastic velocity on that file
  See the result sections below for the design of 05–10.
- Each notebook starts with a parameters cell that loads `config.yaml` (paths via `$DATA`, samples, QC thresholds,
  HVG count, Harmony key, Leiden resolutions, CellTypist model, DE cutoffs). No hardcoded absolute paths, no `os.chdir`.
- Notebooks must run top to bottom (Restart & Run All) without manual edits; no hidden state between cells.
- Free memory explicitly (`del`, `gc.collect()`) after large steps and before loading the next object.
- When Claude needs to run something, prefer running a notebook headless instead of a long chain of ad-hoc scripts:
  `jupyter nbconvert --to notebook --execute --inplace --ExecutePreprocessor.kernel_name=single-cell <nb>.ipynb`.
  Ask before running steps that load the full dataset or take long (QC, Harmony, CellTypist), and check `free -h` first.
- Reusable helper functions (plot style, QC function, pseudobulk aggregation) go in `scripts/sc_utils.py` and are
  imported by the notebooks; do not copy the same function into several notebooks.

## Data
- Inputs live outside the repo in `$DATA/GSE216146/` (`$DATA` = `/path/to/datasets`), all downloaded from GEO on 2025-08-16.
  Never copy them into the repo.
- **Analysis input = the counts files** (user decision 2026-11-13):
  - `GSE216146_expression_matrix.mtx.gz` (122 MB): MatrixMarket `unsigned-integer`, **cells x genes**
    (19,834 x 32,285, 41.8 M non-zeros). Load it with `scu.read_counts(cfg, samples)`: it streams the file in
    chunks and keeps only the selected cells (~10 s, ~1.3 GB). Do not use `scipy.io.mmread` / `sc.read_mtx` on the
    whole file: it was killed for lack of memory (swap full) on 2026-11-13.
  - `GSE216146_genes.tsv.gz`: 32,285 genes, index = gene symbol (+ author HVG columns, ignore them).
  - `GSE216146_cell_metadata.tsv.gz`: 19,834 cells, index = `<barcode>_<biosample>`; columns `biosample`,
    `pathology` (`PN`, `PS`, `CN`, `CS`), `batch` (`D20`, `D21`), author labels `MajorCellType` / `orig_celltype`
    (useful to cross-check annotation), Scrublet `doublet_score` / `predicted_doublet`, plus author QC columns
    (`total_counts` there is SoupX-corrected, not integer; recompute QC from the mtx).
  - `read_counts` asserts that the header is integer, that the mtx dimensions match the genes/metadata row counts,
    and that all entries were read. `obs` keeps only `qc.metadata_columns`; the author QC columns are dropped.
  - Verified 2026-11-13: the mtx is **identical to `raw.X`** of the authors' h5ad (500 random cells, max diff 0),
    with the same cell and gene order. It is not `matrix`, `soupx`, `spliced` or `unspliced`.
- `GSE216146_chemo_brain.h5ad.gz` (638 MB): the **authors' processed object** (not created by the user: it has
  velocyto `spliced`/`unspliced`, `soupx`, `ambiguous`, `X_explained` layers that cannot come from the mtx).
  Same 19,834 cells x 32,285 genes, `X` == `raw.X` = integer UMI counts. Not the main input: counts, QC and all
  steps up to 08 come from the mtx. **Exception (user decision 2026-11-13): `09_pseudotime` reads its `spliced` /
  `unspliced` layers for RNA velocity**, the only practical source (see 09). The decompressed copy is in `data/`
  (694 MB, git-ignored); 09 recreates it when it is missing (decompress once, read with `backed='r'`).
- The cells in the counts files are already filtered by the authors (doublets removed: `predicted_doublet` is
  all `False`), so starting from the mtx does not recover extra cells; it only removes the dependency on the
  processed h5ad.
- Authors' `pct_mt` (max 7 %) was computed on a matrix where `mt-` genes are zero, so their mt filter did nothing.
  Mouse mt genes are lower case `mt-` (13 genes).
- `pathology` codes (from the SRA sample titles): first letter `P` = PBS, `C` = cisplatin; second letter `N` = no
  stimulation, `S` = gamma sensory stimulation (the paper's intervention). So `PN` = PBS nonstim, `CN` = cisplatin
  nonstim. GEO samples GSM6659280–GSM6659291 (mapping GSM -> biosample ID not checked yet).
- Selected samples: control `PN` = D20-6407, D21-2746, D21-2747; chemotherapy `CN` = D20-6409, D21-2750, D21-2751
  (one PN + one CN in batch D20, two + two in D21; `01_qc` asserts this mapping). `PS`/`CS` samples are not used.
- **Batch D20 is lower quality**: higher mt fraction (median ~9–12 % vs ~4 % in D21), bimodal genes/counts with many
  low-complexity cells. Watch for this in clustering (low-quality clusters) and in composition results.

## QC decisions (01_qc)
- Thresholds from the original script: min 100 genes/cell, per-sample upper cut at the 98th percentile of genes,
  ribo < 20 %, author doublet calls, genes in >= 3 cells (applied after merging samples, not per sample).
- Mitochondrial filter: **per sample, median + 3 MAD** (user decision 2026-11-13) instead of a fixed 20 %, because
  20 % removed ~1/3 of the D20 cells. Resulting cut: ~28–37 % in D20, ~9–11 % in D21.
- Result: 11,738 -> 9,832 cells (14–22 % removed per sample; the mt filter alone removes 10–18 %), 32,285 -> 19,941 genes. Per-sample table in
  `results/01_qc_cell_counts.tsv`.
- Gene count after QC is **19,941** (genes in >= 3 cells); earlier notes said 20,009, which was wrong (fixed 2026-11-13).
- **QC bias check** (section in 01, added 2026-11-13; removed cells identified by the authors' `MajorCellType`,
  `obs["qc_fail"]` = first filter that removed the cell; table `01_qc_removal_by_celltype_test.tsv`):
  - **Neurons are heavily removed** by the per-sample mt MAD cut (the cut is set by the glia-dominated
    distribution and neurons have more mt reads): 46 % of neurons in controls, 62 % in cisplatin (overall removal
    52 % vs 71 %; D21 cisplatin samples 86–92 %). So the "fewer neurons/neuroblasts in cisplatin" in 04 is at least
    partly a QC effect; treat neuron/neuroblast composition as unreliable.
  - Microglia: 3.5 % removed in controls vs 9.4 % in cisplatin (p 0.037, FDR 0.29), mostly by the ribo > 20 % filter
    (7.5 % vs 3.4 %). Removed microglia are not more DAM-activated than kept ones (lower homeostatic and IEG scores).
    Since 06 found translation/ribosome terms up in cisplatin microglia, the ribo filter trims that tail: the effect
    is under- rather than over-estimated.
  - Oligodendrocytes: ~35–39 % removed in D20 vs 4–6 % in D21 (mt), a batch effect, not condition.
  - Pre-QC check (authors' labels): **neuroblasts are already lower in all cisplatin samples before QC** (0.2–0.6 % vs
    1.4–1.8 %): robust. Neurons pre-QC 4.8–6.8 % vs 2.8–5.4 % (only D21-2750 low, choroid plexus dilution): the
    neuron decrease is mostly QC. README updated accordingly.
  - **Decision (user, 2026-11-13): keep the current QC**; do not implement cell-type-aware QC for now. The bias is
    emphasized instead in the markdown of 01 (intro), 04, 05, 06 and in the README (QC section + Limitations).
- Never modify or delete files in `$DATA`.

## Environment
- Both envs were recreated on 2026-12-29 at the user's request. The registered kernels work again.
- `pynndescent=0.7.0` is pinned: 0.8.2 builds another kNN graph. Leiden then gives 15 clusters instead of 16 at resolution 0.5, and 03 stops at its cluster check.
- `envs/single-cell.yaml` -> conda env `single-cell` (scanpy 1.12.5, harmonypy, leidenalg, celltypist,
  pydeseq2, decoupler-py, gseapy, ipykernel). Jupyter Lab itself runs from `base`; the `single-cell` env is
  registered as a Jupyter kernel (`python -m ipykernel install --user --name single-cell`).
- `envs/velocity.yaml`: separate env + kernel `velocity`, used only by `10_velocity` (see Pseudotime section).
- Add new packages to `envs/single-cell.yaml` and update the env with `conda env update -f envs/single-cell.yaml`.
- **Always update the locks when an env changes** (user decision 2026-12-29), without asking. Files: `envs/<name>.linux-64.pin.txt`, from `conda list -n <name> --explicit --md5`.
  That format leaves out pip packages. Those of `single-cell` are in `envs/single-cell.pip.pin.txt`.
- `umap-learn<0.6` is pinned: 0.6.0 raises a numba `TypingError` in `sc.pp.neighbors` with scanpy 1.12.5.
- Machine: 8 cores, 15 GB RAM. Load the sparse mtx and subset samples immediately. Avoid dense copies of `X`.

## Layout (inside `single_cell_notebook/`)
- `notebooks/`: the numbered notebooks above (the original `.py` script was deleted after the split)
- `config.yaml`: all parameters read by the notebooks
- `scripts/sc_utils.py`: shared helper functions
- `data/`: `.h5ad` checkpoints (git-ignored, config key `objects_dir`) and the SenMayo gene set (tracked)
- `results/`: tables, tracked; `de/`, `enrichment/`, `communication/` inside it
- `plots/`: all figures, tracked; the README links to them
- `reports/`: `report.html`, tracked (see Report)
- `envs/`: `single-cell.yaml`, `velocity.yaml` and their locks; `cache/gene_sets/`: Enrichr libraries (git-ignored)

## Standardization (2026-12-18)
- Moved: `results/*.h5ad` -> `data/`, `results/tables/` -> `results/`, `results/plots/` -> `plots/`, `results/gene_sets/` -> `cache/`,
  `resources/` -> `data/`, `../environment.yaml` -> `envs/single-cell.yaml` (without snakemake and mamba, not used).
- Removed: `figures/` and `scripts/export_figures.py` (downscaled copies of the plots), the group `.gitignore`.
- Config: `objects_dir` and `cache_dir` added; `tables_dir`, `figures_dir` and `readme_figures` removed. Saved outputs were not touched, so
  01 and 07 still print the old paths.
- Backup: `~/backup-single-cell-2026-12-18/` (bundle, untracked files, checksums, table of moves).
- Done on 2026-12-29: the 10 notebooks ran in a temporary copy with the new envs. The clusters, the significant genes and the pathways with FDR < 0.05 match the tracked tables.
  Numeric differences remain in 05, 06, 08 and 10. In 05 the largest are in Mural/Fibroblast, which has no significant genes: `lfcSE` up to 1.2.
  In 06, FDR values change by up to 0.28, but none crosses 0.05. The tracked outputs were not replaced.
- Locks written on 2026-12-29. Rebuilding both envs from them gave the same packages.
  02, 03, 05, 06 and 10 have no saved outputs.

## Report (2026-12-22)
- `reports/report.html`, built by the repository-level `scripts/single_cell/report.py` (same model as the other `report.py`, user request).
  Run from this folder: `python ../../scripts/single_cell/report.py`. Needs pandas, markdown and pyyaml (the conda `base` env has them).
- No Snakefile: the script reads `config.yaml` directly. It runs no notebook, only reads `results/`, `plots/` and the notebook code.
- Project text is in the `report:` section of `config.yaml`. Some numbers there are typed by hand: check them if the results change.
- The neuroblast fractions before QC come from the GEO metadata, not from `results/`.
- Published with GitHub Pages and listed in the root README. Commit the rebuilt report with the results it describes.

## Integration: Harmony
- Batch key: `biosample` (one sample per batch). Run on the 50-PC PCA of 2,000 HVGs (HVGs per biosample),
  then `sc.pp.neighbors(adata, use_rep="X_pca_harmony")`.
- Use `scu.run_harmony()`, **not** `sc.external.pp.harmony_integrate`: with harmonypy 2.1 the scanpy wrapper
  transposes the result (shape error), and harmonypy returns a Fortran-ordered array that breaks UMAP.
- UMAPs colored by `biosample`, `batch`, `condition` are saved before (`X_umap_uncorrected`) and after Harmony.
- Do not use scVI (dropped from the plan; remove the `scvi` import).
- Result (2026-11-13): before Harmony, D20 cells formed separate islands and control/chemo split inside the
  astrocyte and microglia clusters; after Harmony they mix. Leiden: 12 / 16 / 34 clusters at res 0.15 / 0.5 / 2.0.
  At res 0.5 every cluster maps to one author `MajorCellType` (purity >= 0.9, except a small pericyte cluster at 0.77)
  and no cluster is dominated by D20. Summary: `results/02_cluster_summary_leiden_res_0.50.tsv`.
- **Choroid plexus caveat:** cluster 9 at res 0.5 (choroid plexus, 1,516 cells) is 83 % chemotherapy, but 62 % of it
  comes from one sample (D21-2750: 40 % of its cells vs 3–13 % elsewhere). Likely dissection variability, not a
  treatment effect; treat it as such in `04_composition` (per-sample frequencies, consider excluding choroid plexus
  from the composition test or reporting with and without it).

## Annotation (03_annotation)
- CellTypist model **`Mouse_Whole_Brain.pkl`** (user decision 2026-11-13; adult whole brain, Allen atlas subclasses,
  ~330 labels) instead of the original `Mouse_Postnatal_DentateGyrus` (P12–35 dentate gyrus only). Labels are mapped
  to broad classes by regex (`annotation.celltypist_classes`, `scu.broad_class()`).
- Final labels are set **per Leiden cluster at res 0.5** in `config.yaml` (`annotation.cluster_labels`: `cell_type`,
  `fine`, expected `celltypist` class). The notebook asserts that each cluster's per-cell majority CellTypist class
  matches, so a change in 02 clustering fails loudly. CellTypist majority voting over res 2.0 is stored (`ct_majority`)
  but not used for labels: it called a low-quality neuron subcluster "astrocyte".
- Agreement: every cluster matches the authors' `MajorCellType` (>= 0.9, pericyte/fibroblast 0.77). 12 `cell_type`
  values, 16 `cell_type_fine`. Tissue looks like **hippocampus + choroid plexus** (DG granule neurons, DG
  neuroblasts, Cajal-Retzius cells).
- Notable clusters: `Microglia (IEG-high)` (cluster 3, top markers Egr1/Junb/Zfp36/Ier5: likely dissociation
  stress, beware in DE); `Newly formed oligodendrocyte` (cluster 13, Enpp6/Anln: intermediate stage for 09);
  `Low-quality microglia` (cluster 5, 104 cells, median ~600 genes, CellTypist confidence ~0.01, authors' "Immune"):
  kept with its own label in 03; **excluded from 04 onwards** (user decision 2026-11-13,
  `downstream.exclude_cell_types` in config).
- No lymphocytes or neutrophils: their markers (Cd3e, Ms4a1, S100a8/9) did not pass the gene filter.
- Neurons and neuroblasts are very few in two chemotherapy samples (D21-2750: 11 + 3, D21-2751: 4 + 5 vs 33–69 + 16–29
  in controls). Could be reduced neurogenesis or dissection; D21-2750 also has a huge choroid plexus fraction.
  Treat as a dissection confound in 04 (report per sample).
- **Ambient RNA:** `Ttr` (choroid plexus) is detected in ~55 % of cells of every type, and per sample it tracks the
  choroid plexus fraction (11 % of cells in D20-6407, 100 % in D21-2750, 84 % in D20-6409). Chemotherapy samples
  have more, so ambient genes would appear "up in chemo" in every cell type. In 05: flag/exclude
  `annotation.ambient_genes` (Ttr, Hbb-bs, Hba-a1, and other top choroid plexus genes) from DE hits, or test ambient
  correction. No empty droplets are available (no SoupX on our counts); the authors' `soupx` layer exists in their h5ad.
- Outputs: `data/03_annotated.h5ad`, tables `03_cluster_top_markers.tsv`, `03_cluster_annotation_check.tsv`,
  `03_cell_type_counts.tsv` (input for 04), plots `03_*`.

## Composition (04_composition)
- Propeller-style test (`scu.composition_test()`): per-sample proportions, arcsin-sqrt, OLS `~ batch + condition` per
  cell type, BH FDR; no limma-style variance moderation, 3 residual df -> exploratory. Repeated without choroid plexus
  (renormalized), because its size is dissection-driven (`composition.sensitivity_drop`).
- Result (2026-11-13), no cell type at FDR < 0.1 in either run:
  - **Neuroblast** down in chemotherapy in both runs (log2 ratio -1.7 to -1.9, p ~0.03; all 3 chemo samples below all
    3 controls). Neuron down too (log2 -0.8 to -1.0, p 0.04–0.07). Consistent with reduced hippocampal neurogenesis
    after cisplatin, but n = 3 and dissection could contribute.
  - Microglia "down" (p 0.01) only with choroid plexus included: a dilution artefact, gone without it (p 0.3).
  - Endothelial up without choroid plexus (log2 +0.7, p 0.12).
- Outputs: `04_cell_counts_per_sample.tsv`, `04_proportions_per_sample.tsv`, `04_composition_test.tsv`, plots `04_*`.

## Differential expression (05_pseudobulk_de)
- Pseudobulk = summed `layers["counts"]` per biosample x cell_type (`scu.pseudobulk()`, saved as
  `data/05_pseudobulk.h5ad`). PyDESeq2 0.5.4 per cell type, `~ batch + condition`, Wald test, BH; `lfc_shrunk`
  column = shrunken LFC (for ranking in 06); volcano plots use unshrunken LFC (`scu.plot_volcano()`).
- Sample in a cell type only with >= 10 cells; cell type tested only with >= 2 samples per condition. Tested: 9
  (Astrocyte, BAM, Choroid plexus, Endothelial, Microglia, Mural/Fibroblast, Neuron, OPC, Oligodendrocyte).
  Skipped: Neuroblast (no chemo sample with >= 10 cells), Ependymal (1 chemo sample). Genes: >= 10 counts in >= 3 samples.
- **Flags** (genes kept, not counted as clean hits, grey open circles in volcanos), column `flag`:
  `ambient` (>= 10x higher in choroid plexus, or `annotation.ambient_genes`), `other_type` (>= 20x higher in any
  other cell type: doublets/ambient, e.g. endothelial Cxcl12/Itih5 "up" in oligodendrocytes), `stress` (IEG list),
  `technical` (Gm42418, AY036118, Lars2, Malat1: rRNA-overlap genes, came out "down" in 5 cell types). Context
  columns: `cpm_cell_type`, `top_other_type`, `top_other_ratio`.
- Result (2026-11-13), clean hits padj < 0.05 and |log2FC| >= 0.5 (up/down): Oligodendrocyte 98/96, Microglia 48/32,
  Endothelial 20/15, Astrocyte 20/7, OPC 12/2, BAM 2/2, Choroid plexus 2/0, Neuron 1/0, Mural/Fibroblast 0/0.
- Biology worth following: p53 target **Phlda3 up in endothelium (log2 +2.5, clean)**, consistent with cisplatin DNA
  damage and relevant for 07 (senescence). Cdkn1a (p21) "up" in oligodendrocytes (log2 +3.6, padj 0.048) is flagged
  `other_type` (18 CPM there vs 34x higher in endothelium): possibly contamination, do not report it as oligodendrocyte
  biology without checking at single-cell level. Endothelium: Vwf, Igfbp3, Vcam1,
  Adm, Serpine2 up; Mt1/Mt2 down. Astrocytes: Agt, Etnppl up. Oligodendrocytes: Itgad, Gstp1, Gstm1 (glutathione
  detox) up. `Rbm3` (cold-inducible) up in 4 types: handling temperature or cisplatin hypothermia, unflagged; interpret
  with care. Hist genes change in several types (unclear).
- Outputs: `results/de/<cell_type>.tsv`, `05_de_summary.tsv`, `05_de_shared_genes.tsv`, plots `05_volcano_*`,
  `05_de_counts.png`.

## Enrichment (06_enrichment)
- gseapy 1.3.2 `prerank` per cell type (the 9 tested in 05) and per library (FDR within library), ranking = DESeq2
  Wald `stat`, **flagged genes removed** from the ranking. 1000 permutations, set size 10–500, seed 0.
- Libraries: Enrichr `GO_Biological_Process_2025`, `KEGG_2019_Mouse`, `MSigDB_Hallmark_2020` (downloaded once via
  `gp.get_library(organism="Mouse")`, cached in `cache/gene_sets/`; Enrichr symbols are UPPER-case, so ranked
  genes are upper-cased) + **SenMayo** `data/SAUL_SEN_MAYO.mouse.gmt` (MSigDB mouse `SAUL_SEN_MAYO`,
  117 genes, 101 in the data; source in `data/README.md`). ORA was planned as a secondary view but not done.
- **SenMayo result (2026-11-13):** up in **Endothelial (NES 1.84, p = 0.002**; leading edge Igfbp3, Serpine2, Ang,
  Icam1, Fas, Cxcl1, Edn1 ...), trend up in Microglia (NES 1.32, p = 0.09; Icam1, Il6, Plaur, Tnf, Il1b ...);
  down in BAM (NES -1.71, p = 0.01) and trend down in Astrocyte (p = 0.07). Others n.s.
- Hallmarks: p53 pathway up in endothelium, microglia and oligodendrocytes (FDR < 0.05; fits the cisplatin DNA-damage
  signal from 05); endothelium also hypoxia, glycolysis, EMT up and interferon alpha/gamma down; microglia
  interferon, TNF/NF-kB, IL-6/JAK/STAT3, inflammatory response, complement up; astrocytes mTORC1, protein secretion,
  cholesterol homeostasis down.
- Caveat: "cytoplasmic translation"/ribosome terms are the top hits up in microglia, BAM and mural cells; ribosomal
  protein genes are sensitive to technical/batch effects, treat with care.
- Outputs: `results/enrichment/<cell_type>.tsv`, `06_gsea_all.tsv`, `06_senmayo_gsea.tsv`, plots `06_senmayo_nes`,
  `06_senmayo_gsea_<cell_type>`, `06_hallmark_heatmap`, `06_go_dotplot`.

## Senescence scores (07_senescence)
- **SenePy** = PyPI `senepy` 1.0.1 (github mousepixels/senepy): senescence "hubs" per tissue x cell type from Tabula
  Muris Senis; `load_hubs(species="Mouse", sig_type="cell_type")` (v2) has 43 signatures, the only brain one is
  microglia (97 genes, 48 in our data). Scoring `senepy.score_hub()` = binarized expression weighted by hub
  importance minus expression-matched control genes (Seurat-like), run **within each cell type**.
  It imports `pkg_resources`, so the env pins `setuptools<81` (pip-installed in env `single-cell`, recorded in
  `envs/single-cell.yaml`).
- Signatures (`scu.senepy_signatures()`): **universal** = all 43 signatures merged with SenePy's permutation threshold
  (genes in >= 4 signatures, 1155 genes); **matched** where available (`senescence.matched`: microglia, endothelial,
  BAM via macrophage/Kupffer, mural via fibroblast/smooth muscle). Hemoglobins/mt/ambient genes removed: the
  universal signature was otherwise led by Hba-a1/Hbb (blood in the atlas). **SenMayo** via `sc.tl.score_genes`.
- Stats per biosample x cell type (>= 10 cells): mean score and fraction of "high" cells (> 95th percentile of
  control cells of that type), OLS `~ batch + condition` (`scu.ols_by_column()`, shared with 04).
- Result (2026-11-13), nothing at FDR < 0.1; nominal:
  - **SenMayo in endothelium**: high-score cells 5 % -> 13.5 % (p = 0.014), mean up (p = 0.027). Agrees with the 06
    GSEA (SenMayo NES 1.84 in endothelium) and the p53/Phlda3 signal in 05: the most consistent senescence finding.
  - SenePy universal in microglia: high-score cells 6.7 % -> 14.4 % (p = 0.026), mean p = 0.06.
  - SenMayo in oligodendrocytes mean up (p = 0.04, small effect); SenePy universal in choroid plexus up (p = 0.02).
  - The three scores agree poorly within cell types (Spearman mostly |rho| < 0.3; BAM universal vs matched -0.68):
    signatures built in other tissues/ages transfer badly to brain; report SenePy as exploratory.
- Outputs: `results/07_senescence_scores.tsv.gz` (per-cell scores; replaces the planned `07_senescence.h5ad`),
  `07_senescence_tests.tsv`, plots `07_umap_scores`, `07_scores_per_sample`, `07_frac_high_per_sample`.

## Cell-cell communication (08_cell_communication)
- LIANA+ = PyPI `liana` 2.1.1 (pip-installed, recorded in `envs/single-cell.yaml`; added only mudata, plotnine, mizani,
  pooch). Resource `mouseconsensus` (3989 pairs) minus ribosomal/mt genes (`communication.exclude_gene_regex`;
  Rpsa "laminin receptor" and Rps19 came up as artefacts). `expr_prop` 0.1, `min_cells` 10, 1000 permutations.
- The default `rank_aggregate` does NOT include CellChat; the notebook builds
  `li.mt.AggregateClass(li.mt.aggregate_meta, methods=[cellphonedb, connectome, logfc, natmi, singlecellsignalr,
  cellchat])` and runs it `by_sample`.
- Three views: (1) consensus per sample, count of interactions with `specificity_rank` <= 0.05 per sender -> receiver,
  OLS `~ batch + condition` only for pairs present in all 6 samples (with 5 samples the fit is near-perfect by chance:
  gave a spurious p ~ 0); (2) CellChat method per condition, pooled cells (descriptive); (3) `li.mt.df_to_lr` on the
  05 DE tables (flagged genes removed): "concordant" = ligand (sender) and receptor (receiver) change in the same
  direction, one padj < 0.05 and the other nominal p < 0.05.
- Result (2026-11-13): fewer significant interactions per sample in chemotherapy (2137–2526 vs 1638–3441; D20-6407
  low) and fewer Astrocyte -> OPC / -> Oligodendrocyte interactions (p 0.02–0.03, FDR 0.56). CellChat pooled: 7263
  vs 6202 significant interactions, similar total strength. **39 concordant DE interactions**, led by endothelial
  ligands up towards microglia (Vwf, Serpine2 -> Lrp1; Adm -> Gpr84; Adm -> Ackr3 on OPC), BAM Bmp2 down with
  Bmpr1b/Bmpr2 down in microglia and OPC, and integrin/ECM signalling to oligodendrocytes down (Vcam1, Col4a1,
  Timp2, Adam15/17 -> Itgb1 complexes). SASP (SenMayo) ligands changed: Serpine2 (endothelial, up), Icam1
  (microglia, up), Bmp2 (BAM, down), Timp2 (microglia, down). Fits the endothelial activation/SenMayo signal (05–07).
- Outputs: `results/communication/consensus_by_sample.tsv.gz`, `cellchat_by_condition.tsv.gz`,
  `de_interactions.tsv.gz`; tables `08_consensus_pair_counts_test.tsv`, `08_sasp_ligand_interactions.tsv`; plots
  `08_consensus_pair_counts`, `08_cellchat_differential`, `08_de_interactions_top`.

## Pseudotime (09_pseudotime) and RNA velocity (10_velocity)
- **OPC -> oligodendrocyte is not in the data:** with OPC included, OPC are disconnected from all oligodendrocytes
  (PAGA connectivity 0; DPT = inf for oligodendrocytes; Enpp6 in 1 % of OPC, no committed OPC). Trajectory analysed:
  **newly formed -> mature oligodendrocyte** (2,496 cells), global Harmony PCs (a lineage-only PCA scrambled the
  order), 15 neighbors, DPT rooted at the newly formed cell with the highest Enpp6. Median DPT: newly formed 0.36 <
  Oligodendrocyte 1 0.53 < Oligodendrocyte 2 0.59; Enpp6 falls (rho -0.6), Opalin rises (+0.47) along pseudotime.
  The two mature clusters are probably two mature states, not a strict sequence.
- 09 result: median pseudotime does not differ (p 0.45), but the **mature-state balance shifts: Oligodendrocyte 1
  24 % -> 35 % of the lineage (p 0.02, FDR 0.056), Oligodendrocyte 2 65 % -> 55 % (p 0.03)** in chemotherapy.
- Author layers are read with `scu.read_h5ad_layers()` (h5py, only the needed rows/cols): anndata backed mode loads
  layers fully and the authors' file also has large dense layers -> the kernel died (OOM) on 2026-11-13. Layers are
  kept **int32**: scVelo treats float layers as already normalized and silently skips normalization.
- **scVelo env:** scvelo 0.3.4 breaks with pandas 3 / numpy 2.5 (`pd.unique` on lists in `recover_dynamics`;
  "setting an array element with a sequence" in `velocity` / `velocity_graph`), so it was removed from `single-cell`
  and runs in a separate env `velocity` (`envs/velocity.yaml`: python 3.11, scvelo 0.3, pandas<2.3, numpy<2;
  kernel `velocity` registered). scvelo 0.3.4 has no `filter_genes_dispersion` and `filter_and_normalize` no longer
  takes `n_top_genes`: HVGs via `sc.pp.highly_variable_genes(batch_key="biosample")` after `sc.pp.log1p`.
- 10 result: unspliced fraction is a batch effect (D20 ~44 %, D21 ~31 %). **Stochastic model** used: velocity
  pseudotime agrees with DPT (Spearman 0.63; 0.65 D20, 0.62 D21), Oligodendrocyte 2 is the end point, but the
  inferred origin sits in Oligodendrocyte 1 rather than in newly formed cells ("uncertain root" warning). The
  **dynamical model reverses the direction** (rho -0.47; latent time newly formed 0.83 vs mature 0.27), so it is only
  a documented check. Chemo vs control: median velocity pseudotime 0.76 -> 0.71 (p 0.08), confidence slightly higher
  (p 0.02). Together with 09: chemotherapy cells tend to sit less towards the Oligodendrocyte 2 end state;
  suggestive, n = 3 vs 3.
- Outputs: `results/09_pseudotime_obs.tsv.gz`, `data/09_lineage_velocity_input.h5ad`, `results/10_velocity_obs.tsv.gz`,
  tables `09_*`, `10_*`, plots `09_*`, `10_*`. The decompressed authors' h5ad stays in `data/` (git-ignored).

## Original design of 05–09 (2026-11-13; all implemented — where the result sections above differ, they win)
Requested by the user: SenePy, CellChat, SenMayo enrichment, DE with volcano plots per cell type, pseudotime.
Implement one notebook at a time, in order (05 -> 09); 05–07 build on each other, 08 and 09 only need `03`.
Common rules: the unit of replication is the **biosample** (3 vs 3); never test cells as replicates. Every model or
sample-level test includes `batch` (each batch has one or two samples per condition), because D20 has higher mt %
and D20-6409 (chemotherapy) is the worst sample (see QC decisions). Cell types come from `03_annotation`.

### 05_pseudobulk_de: DE + volcano plots per cell type
- Sum `layers["counts"]` per biosample x cell_type (`scu.pseudobulk()`), keep cell types with
  >= `pseudobulk.min_cells_per_sample` cells in >= `min_samples_per_group` samples per condition (report skipped ones).
- PyDESeq2 per cell type, design `~ batch + condition`, contrast Chemotherapy vs Control; apply lfc shrinkage
  for plotting/ranking. Save one table per cell type `results/de/<cell_type>.tsv` + a summary table (n up/down).
- Volcano plot per cell type with `scu.plot_volcano()` (log2FC vs -log10 padj, cutoffs from config, top genes
  labelled), saved as `plots/05_volcano_<cell_type>.png`, plus one multi-panel overview figure.
- Check whether `mt-` / stress genes (e.g. `Fos`, `Jun`, `Hsp*`) dominate the hits, especially in D20-heavy types.

### 06_enrichment: GO/KEGG + SenMayo
- SenMayo (Saul et al. 2022, Nat Commun 13:4827, doi:10.1038/s41467-022-32552-1): use the **mouse** list from the
  paper's Supplementary Data, stored as `data/senmayo_mouse.tsv` (tracked in git, with source and download date
  in a header comment; check the gene symbols against `var_names` and report missing ones).
- gseapy `prerank` per cell type on the DE statistic (Wald `stat`), gene sets = GO_Biological_Process_2023,
  KEGG_2019_Mouse and SenMayo (custom GMT) in the same run. Also ORA of significant genes as a secondary view.
- Output `results/enrichment/<cell_type>.tsv`; a heatmap of SenMayo NES/FDR across cell types; leading-edge genes.

### 07_senescence: SenePy + SenMayo cell scores
- SenePy (Python package `senepy`, senescence hubs derived from aging atlases; Sanborn et al.): score each cell
  with the mouse hubs that match the cell type (brain / closest tissue). Before implementing, check the package API,
  install route (pip) and whether brain hubs exist for these cell types; record it here.
- SenMayo per-cell score: `decoupler` AUCell (or `sc.tl.score_genes`) with `data/senmayo_mouse.tsv`.
- Statistics: average each score per biosample x cell_type, then compare conditions on the 6 sample values
  (linear model `score ~ batch + condition`, report effect size; exploratory with n = 3 vs 3).
  Plots: UMAP of scores, per-sample box/strip plots per cell type. Correlate SenePy vs SenMayo scores.
- Senescent cells are rare: also report the fraction of cells above a score threshold (e.g. top 5 % of controls).

### 08_cell_communication: LIANA+ (CellChat method)
- **Decision (user, 2026-11-13): LIANA+ in Python** (`liana` package, current env), not the R CellChat package.
  Use its CellChat method plus the rank aggregate of methods, mouse resource (`mouseconsensus`).
- Run per sample and compare conditions with `~ batch + condition` (LIANA+ multi-sample / differential workflow,
  e.g. pseudobulk DE of ligands and receptors), on log-normalized `X`,
  cell types with >= 10 cells per sample. Compare chemo vs control interactions, focus on glia (astrocyte,
  microglia, oligodendrocyte) and, if relevant, SASP ligands from SenMayo.

### 09_pseudotime: trajectories (requested 2026-11-13)
- Adult brain: most cell types are terminal, so pseudotime is only meaningful for lineages with intermediate states.
  Default lineage: **OPC (cluster 7) -> newly formed oligodendrocyte (cluster 13) -> mature oligodendrocyte
  (clusters 1, 2)** (~490 OPC + ~250 newly formed + ~2,250 mature;
  chemotherapy-related cognitive impairment is linked to OPC/myelin damage). Optional: Progenitor -> neuron
  (only ~90 progenitors: probably too few), microglia homeostatic -> activated (a state axis, not a lineage).
- Method: subset the lineage, recompute neighbors on Harmony PCs, PAGA for topology, `sc.tl.dpt` with the root in
  the OPC cluster (`Pdgfra`/`Cspg4` high); check marker gradients (`Pdgfra` -> `Bmp4`/`Enpp6` -> `Mog`/`Mbp`).
  No new packages needed. Palantir / CellRank only if DPT is unstable.
- Comparison: pseudotime distribution and fraction of cells per stage, per sample (`~ batch + condition`), plus
  genes changing along pseudotime (and whether the trend differs by condition).
- **RNA velocity (decision 2026-11-13: use the authors' h5ad).** The `spliced`/`unspliced` layers exist only in the
  authors' h5ad. Plan: decompress the h5ad (helper `scu.decompress_author_h5ad()`), open it `backed='r'`, take only
  the cells of the lineage subset (match by `obs_names`, identical to the mtx order; assert all found) and our
  filtered genes, copy `spliced`/`unspliced` into the subset AnnData. Then scVelo: `filter_and_normalize`
  (on spliced/unspliced only; keep our `X`), `moments` on the Harmony neighbors, `recover_dynamics` +
  `velocity(mode="dynamical")`, `velocity_graph`, stream plot on the lineage UMAP, latent time. Compare velocity
  direction with DPT, and latent time per sample (`~ batch + condition`).
  Caveats: the layers come from a separate velocyto quantification (spliced + unspliced != mtx counts, normal);
  check the unspliced fraction per sample (expect ~15–30 %; D20 may differ) before trusting velocities; with 3 vs 3,
  treat velocity as descriptive. Check scVelo compatibility with scanpy 1.12 / current anndata before installing;
  CellRank (velocity + pseudotime kernels) is an optional extension.
  The only other source is the raw FASTQ (SRA `SRP403578` / BioProject `PRJNA892229`, 12 runs, NovaSeq 6000,
  checked via ENA 2026-11-13): ~56–104 GB of fastq.gz per sample, ~440 GB for the six selected samples. Re-quantifying
  (STARsolo `Velocyto` or kb-python `nac`) needs ~32 GB RAM for the mouse index and far more disk than this machine
  has (15 GB RAM, ~88 GB free), so it is not feasible locally.

### Config / environment changes needed
- `config.yaml`: new sections `senescence` (senmayo file, SenePy species/tissue, score method),
  `communication` (LIANA methods, resource, min cells) and `pseudotime` (lineages, root cell type, markers); `pseudobulk.design: "~ batch + condition"`; volcano label count.
- `environment.yaml`: add `senepy` (pip), `liana` (pip) and `scvelo`; update `sc_utils.py` with
  `pseudobulk()`, `plot_volcano()`, `read_gene_set()`.
- New tracked folder `data/` for small gene lists (SenMayo).

## Known issues in the original script (all fixed in the notebooks; script deleted 2026-11-13)
- `os.chdir("/path/to/SC")` points to a folder that no longer exists; use config paths.
- `read_h5ad(..., as_sparse=())` is meaningless; drop it.
- `sc.concat(out)` does not create a `batch` column, but HVG/plots use `batch_key="batch"`.
  Use `sc.concat(out, label="biosample", keys=samples)` or the existing `biosample` column.
- "Integration" section does no batch correction (see Harmony above).
- `sc.pp.pca` and `sc.tl.pca` both run; `use_highly_variable` is deprecated (use `mask_var="highly_variable"`).
- No-op lines: `adata.obs.sort_values('total_counts')`, `adata.obs.groupby('biosample')`.
- Cell counting uses the `doublet` column and renames `initial_size_spliced` as a hack; replace with
  `obs.groupby(['biosample','pathology','cell_type'], observed=True).size()`.
- `map_condition` is applied after plots/annotation that already used `pathology`; apply it once, early.
- CellTypist model `Mouse_Postnatal_DentateGyrus.pkl` did not fit (postnatal DG only): replaced, see Annotation.
- Plots are shown, not saved. Every key figure must also be written to `plots/`.
- `gseapy` imported but no enrichment yet.

## Next steps
- [x] Create repo `single-cell-rna-seq`, `.gitignore`, `environment.yaml` (2026-11-13)
- [x] Remove `single_cell_rna_seq/` from `~/github/projects` and push both repos (2026-11-13)
- [x] Write `config.yaml` and `scripts/sc_utils.py` (2026-11-13)
- [x] `01_qc.ipynb` (2026-11-13): 9,832 cells x 19,941 genes -> `data/01_qc.h5ad`
- [x] Switch `01_qc.ipynb` to the counts files (2026-11-13): `config.yaml` `paths.counts_mtx` / `genes_tsv` /
      `cell_metadata_tsv` + `qc.metadata_columns`, `scu.read_counts()`; 01 + 02 rerun, tables identical
- [x] `02_integration_clustering.ipynb` with Harmony (2026-11-13) -> `data/02_integrated.h5ad`
- [x] `03_annotation.ipynb` (2026-11-13): CellTypist Mouse_Whole_Brain + markers -> `data/03_annotated.h5ad`
- [x] `04_composition.ipynb` (2026-11-13): propeller-style test with/without choroid plexus
- [x] `05_pseudobulk_de.ipynb` (2026-11-13): pseudobulk + PyDESeq2 `~ batch + condition` + volcano per cell type
- [x] `06_enrichment.ipynb` (2026-11-13): gseapy prerank GO/KEGG/Hallmark + SenMayo
- [ ] Compare 05/06 with the `~/github/bulk-rna-seq` results
- [x] `07_senescence.ipynb` (2026-11-13): SenePy universal/matched + SenMayo per-cell scores, tested per sample
- [x] `08_cell_communication.ipynb` (2026-11-13): LIANA+ consensus incl. CellChat, CellChat per condition, DE-based interactions
- [x] `09_pseudotime.ipynb` (2026-11-13): PAGA + DPT, newly formed -> mature oligodendrocytes (OPC disconnected)
- [x] `10_velocity.ipynb` (2026-11-13): scVelo stochastic in env `velocity` (dynamical reversed, kept as check)
- [x] README (`single_cell_notebook/README.md`) + root README table/env section (2026-11-13). Figures: the README
      links to `plots/`
- [x] Deleted the original script `notebooks/cisp_kim_Scanpy_GSE216146.py` and `envs/scanpy.yaml` (2026-11-13; still in git history, commit d39adbb)

## Conventions
- Code, comments, Markdown cells, README and commit messages in English (translate existing Portuguese comments).
- Clear notebook outputs before committing (`jupyter nbconvert --clear-output --inplace notebooks/*.ipynb`);
  results are shown through `plots/` and the README, not through committed outputs.
- Raw counts stay in `layers["counts"]`; DE uses counts, plots/annotation use log-normalized `X`.
- Set random seeds (`random_state`) for PCA/Harmony/UMAP/Leiden.
- Ask before changing QC thresholds, sample selection, or the annotation model, since they change all downstream results.
- Never commit h5ad/mtx/large result files; `CLAUDE.md` is versioned.
- Only touch files inside this repository (and read-only access to `$DATA`).
