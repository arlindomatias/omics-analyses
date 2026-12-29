# Cisplatin "chemo brain" at single-cell resolution (GSE216146)

Scanpy re-analysis of mouse brain single-cell RNA-seq, **cisplatin** vs **control (PBS)**, in ten numbered notebooks.

> **Exploratory.** There are three samples per condition, in two batches of different quality. Every test uses the sample, not
> the cell, as the replicate, with batch as a covariate. Few results pass multiple-testing correction. Nominal p-values are
> given when FDR is not reached.

**Report:** [HTML report with all results](https://arlindomatias.github.io/omics-analyses/single-cell-rna-seq/single_cell_notebook/reports/report.html)

## Dataset

Only the samples without gamma sensory stimulation are used.

| Biosample | Condition | Batch | Cells after QC |
|---|---|---|---|
| D20-6407 | Control (PN) | D20 | 988 |
| D21-2746 | Control (PN) | D21 | 2,384 |
| D21-2747 | Control (PN) | D21 | 1,650 |
| D20-6409 | Cisplatin (CN) | D20 | 1,591 |
| D21-2750 | Cisplatin (CN) | D21 | 2,312 |
| D21-2751 | Cisplatin (CN) | D21 | 907 |

The inputs are the GEO count files `GSE216146_expression_matrix.mtx.gz`, `GSE216146_genes.tsv.gz` and
`GSE216146_cell_metadata.tsv.gz`. The authors had already filtered the cells and removed doublets. Their object
`GSE216146_chemo_brain.h5ad.gz` is used only for the spliced and unspliced layers of the RNA velocity.

## Workflow

| Notebook | What it does | Main methods |
|---|---|---|
| [`01_qc`](notebooks/01_qc.ipynb) | Quality control per sample, normalization | Scanpy; mitochondrial cut at median + 3 MAD |
| [`02_integration_clustering`](notebooks/02_integration_clustering.ipynb) | Batch correction, UMAP, clustering | Harmony, Leiden |
| [`03_annotation`](notebooks/03_annotation.ipynb) | Cell types, ambient RNA check | Marker genes, CellTypist |
| [`04_composition`](notebooks/04_composition.ipynb) | Cell-type proportions per sample | propeller-style test |
| [`05_pseudobulk_de`](notebooks/05_pseudobulk_de.ipynb) | DE per cell type, with technical genes flagged | PyDESeq2 `~ batch + condition` |
| [`06_enrichment`](notebooks/06_enrichment.ipynb) | GSEA per cell type | gseapy; GO BP, KEGG, Hallmark, SenMayo |
| [`07_senescence`](notebooks/07_senescence.ipynb) | Senescence scores per cell, tested per sample | SenePy, SenMayo |
| [`08_cell_communication`](notebooks/08_cell_communication.ipynb) | Ligand-receptor inference | LIANA+, CellChat |
| [`09_pseudotime`](notebooks/09_pseudotime.ipynb) | Oligodendrocyte maturation | PAGA, diffusion pseudotime |
| [`10_velocity`](notebooks/10_velocity.ipynb) | RNA velocity of the same lineage | scVelo, stochastic model |

Output names in [`results/`](results) and [`plots/`](plots) start with the number of the notebook.

## Results

### Quality control and annotation

9,832 cells and 19,941 genes remain after QC, in twelve cell types. The labels match those of the authors: agreement is at
least 0.9, and 0.77 for pericytes/fibroblasts. The tissue is hippocampus plus choroid plexus.

> **QC bias: read before interpreting neurons and microglia.**
> - **Neurons:** the mitochondrial cut removes 46% of them in controls and 62% after cisplatin. Before QC their proportions
>   barely differ. Do not interpret neuron composition or neuron DE.
> - **Microglia:** the ribosomal filter removes 9.4% after cisplatin vs 3.5% in controls. Ribosome and translation changes
>   are probably under-estimated.
> - **Neuroblasts:** their decrease after cisplatin is already present before QC.

![Cell types](plots/03_umap_cell_type.png)

### Composition

No cell type passes FDR < 0.1. **Neuroblasts** are lower in all three cisplatin samples than in every control (log2 ratio -1.7
to -1.9, p = 0.03). This fits reduced hippocampal neurogenesis, although dissection may contribute. Two other apparent decreases
are artefacts: microglia follow the choroid plexus fraction of one sample, and mature neurons follow the QC.

![Composition per sample](plots/04_proportions_by_condition.png)

### Differential expression and enrichment

Unflagged DEGs (padj < 0.05, |log2FC| ≥ 0.5): oligodendrocytes 194, microglia 80, endothelium 35, astrocytes 27, OPC 14.
Flags cover ambient RNA, genes of other cell types, stress genes and rRNA artefacts.

- **Endothelium responds most clearly.** The p53 target *Phlda3* and the activation genes *Vwf*, *Vcam1*, *Igfbp3* and *Adm* go
  up. The SenMayo senescence set is enriched (NES 1.84, p = 0.002).
- **Hallmarks** (FDR < 0.05): the p53 pathway goes up in endothelium, microglia and oligodendrocytes. Interferon, TNF/NF-kB,
  IL-6/JAK/STAT3 and complement go up in microglia.

![Volcano plots](plots/05_volcano_overview.png)
![SenMayo NES](plots/06_senmayo_nes.png)

### Senescence scores

With SenMayo, high-scoring endothelial cells rise from 5% to 13.5% with cisplatin (p = 0.014), in line with the GSEA. With SenePy,
high-scoring microglia rise from 6.7% to 14.4% (p = 0.026). The scores agree poorly within cell types, so the SenePy results are
exploratory.

### Cell-cell communication

In 39 interactions, the ligand and the receptor change in the same direction:

- **Endothelium to microglia, up:** *Vwf* and *Serpine2* to *Lrp1*, *Adm* to *Gpr84*.
- **Border-associated macrophages to microglia and OPC, down:** *Bmp2* to *Bmpr1b/Bmpr2*.
- **Integrin and matrix signalling to oligodendrocytes, down:** *Vcam1*, *Col4a1* and *Timp2* to *Itgb1* complexes.

### Oligodendrocyte maturation

The trajectory goes from newly formed to mature oligodendrocytes, because no committed OPC were captured. Cisplatin does not
change the median pseudotime. It shifts the balance between the two mature states: Oligodendrocyte 1 goes from 24% to 35% of the
lineage (p = 0.02, FDR 0.056).

RNA velocity agrees with the pseudotime (Spearman 0.63) and with its end state. But it places the origin in Oligodendrocyte 1,
not in the newly formed cells. The dynamical model reverses the direction, a known failure in near-steady-state populations, so
it is only a check.

![Pseudotime](plots/09_umap_pseudotime.png)

## Limitations

- **Batch.** D20 is of lower quality and holds one control and one cisplatin sample.
- **Ambient RNA.** There are no empty droplets, so it cannot be removed. *Ttr* is detected in about 55% of all cells. Affected
  genes are flagged.
- **QC bias.** See the note above; notebook 01 has the details per cell type.
- **Dissection.** It varies between samples: choroid plexus is 40% of the cells in D21-2750, and two cisplatin samples have very
  few neurons.
- **Velocity.** Its layers come from the authors' quantification, not from the raw reads.

## Running

All parameters are in [`config.yaml`](config.yaml), shared functions in [`scripts/sc_utils.py`](scripts/sc_utils.py).
The full chain takes about 15 minutes on 8 cores and 15 GB of RAM.

```bash
conda env create -f envs/single-cell.yaml
conda activate single-cell
python -m ipykernel install --user --name single-cell

# only for 10_velocity: scVelo 0.3 does not work with pandas 3 / numpy 2.5
conda env create -f envs/velocity.yaml
conda activate velocity && python -m ipykernel install --user --name velocity

# or rebuild the exact environments from the locks (linux-64), instead of the two `conda env create` lines
conda create -n single-cell --file envs/single-cell.linux-64.pin.txt
conda run -n single-cell pip install --no-deps -r envs/single-cell.pip.pin.txt
conda create -n velocity --file envs/velocity.linux-64.pin.txt

export DATA=/path/to/datasets   # the GEO files are in $DATA/GSE216146/
jupyter lab   # run the notebooks in order, from this folder
```

To rebuild only the report from the saved tables and figures (needs pandas, markdown and pyyaml):

```bash
python ../../scripts/single_cell/report.py
```

## Data

GEO [GSE216146](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE216146), raw reads in SRA `SRP403578`, BioProject
`PRJNA892229`. Please cite the original authors.

## References

- Wolf, Angerer & Theis (2018). SCANPY. *Genome Biology* 19:15.
- Korsunsky et al. (2019). Harmony. *Nature Methods* 16:1289–1296.
- Domínguez Conde et al. (2022). CellTypist. *Science* 376:eabl5197. Model `Mouse_Whole_Brain`, based on
  Yao et al. (2023), *Nature* 624:317–332.
- Phipson et al. (2022). propeller. *Bioinformatics* 38:4720–4726.
- Muzellec et al. (2023). PyDESeq2. *Bioinformatics* 39:btad547.
- Fang et al. (2023). GSEApy. *Bioinformatics* 39:btac757.
- Saul et al. (2022). SenMayo. *Nature Communications* 13:4827.
- SenePy, M. Sanborn: <https://github.com/mousepixels/senepy>.
- Dimitrov et al. (2024). LIANA+. *Nature Cell Biology* 26:1613–1622.
- Bergen et al. (2020). scVelo. *Nature Biotechnology* 38:1408–1414.
