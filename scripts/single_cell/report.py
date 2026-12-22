"""HTML report of a single-cell notebook project: input -> QC -> integration -> annotation -> composition ->
pseudobulk DE -> enrichment -> senescence -> communication -> pseudotime and velocity.

Same model as the other report.py scripts, but the project has no Snakefile, so it runs directly from the project folder:
    python ../../scripts/single_cell/report.py
Project-specific text comes from the `report` section of config.yaml, every number is computed from results/ and every
figure is read from plots/. No notebook is run. Needs pandas, markdown and pyyaml.
"""
import glob
import json
import os
import re
import sys
from types import SimpleNamespace

import pandas as pd
import yaml

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from html_report import Report  # noqa: E402

with open("config.yaml", encoding="utf-8") as fh:
    cfg = yaml.safe_load(fh)
prm = SimpleNamespace(**cfg["report"])
P, OUT = "plots", "reports/report.html"
ref = cfg["reference_condition"]
trt = next(c for c in cfg["condition_labels"].values() if c != ref)
qcfg, icfg, pb, enr = cfg["qc"], cfg["integration"], cfg["pseudobulk"], cfg["enrichment"]
scfg, ccfg = cfg["senescence"], cfg["communication"]


def read(name, **kw):
    return pd.read_csv(f"results/{name}", sep="\t", **kw)


def bh(p):
    """Benjamini-Hochberg adjusted p-values."""
    s = p.sort_values(ascending=False)
    return (s * len(s) / range(len(s), 0, -1)).cummin().clip(upper=1).reindex(p.index)


def slug(cell_type):
    return re.sub(r"[^A-Za-z0-9]+", "_", cell_type)


def notebook_code():
    """{figure name: (cell source, notebook)} for the notebook cells that save a figure."""
    blocks = {}
    for path in sorted(glob.glob(prm.code_notebooks)):
        with open(path, encoding="utf-8") as f:
            cells = json.load(f)["cells"]
        for cell in cells:
            src = "".join(cell["source"])
            if cell["cell_type"] == "code":
                for name in re.findall(r'"(\d\d_\w+?)(?:\.png)?"', src):
                    if os.path.exists(f"{P}/{name}.png"):
                        blocks[name] = (src, os.path.basename(path))
    return blocks


qc = read("01_qc_cell_counts.tsv")
removal = read("01_qc_removal_by_celltype_test.tsv", index_col=0)
ann = read("03_cluster_annotation_check.tsv")
comp = read("04_composition_test.tsv", index_col=0)
de_sum, shared = read("05_de_summary.tsv", index_col=0), read("05_de_shared_genes.tsv")
gsea, senmayo = read("06_gsea_all.tsv"), read("06_senmayo_gsea.tsv")
sen = read("07_senescence_tests.tsv")
pairs = read("08_consensus_pair_counts_test.tsv")
lr = read("communication/de_interactions.tsv.gz")
cons = read("communication/consensus_by_sample.tsv.gz", usecols=["biosample", "specificity_rank"])
pt = read("09_condition_test.tsv", index_col=0)
vel, stages, vel_obs = read("10_condition_test.tsv", index_col=0), read("10_velocity_by_stage.tsv"), read("10_velocity_obs.tsv.gz")

excluded = cfg["downstream"]["exclude_cell_types"]
cells_before, cells_after = int(qc["cells_before"].sum()), int(qc["cells_after"].sum())
clean = (de_sum["up"] + de_sum["down"]).sort_values(ascending=False)
senmayo["p_BH_cell_types"] = bh(senmayo["NOM p-val"])
conc = lr[lr["concordant"]]
dropped = "_".join(cfg["composition"]["sensitivity_drop"]).replace(" ", "_")


def rho(col):
    return vel_obs[col].corr(vel_obs["dpt_pseudotime"], method="spearman")


def de_genes(cell_type, genes):
    d = read(f"de/{slug(cell_type)}.tsv").set_index("gene").loc[genes]
    ok = (d["padj"] < pb["padj"]) & (d["log2FoldChange"].abs() >= pb["lfc"]) & d["flag"].isna()
    assert ok.all(), f"not clean hits in {cell_type}: {list(d.index[~ok])}"
    return ", ".join(f"*{g}* ({v:+.1f})" for g, v in d["log2FoldChange"].items())


def hallmark(cell_type, sign):
    d = gsea[gsea["library"].str.contains("Hallmark") & (gsea["cell_type"] == cell_type)
             & (gsea["FDR q-val"] < enr["fdr"]) & (gsea["NES"] * sign > 0)]
    return ", ".join(d.sort_values("NES", key=abs, ascending=False)["Term"]) or "none"


r = Report(prm.title, subtitle=prm.subtitle)
r.code_blocks = notebook_code()
n_ref, n_trt = (qc["condition"] == ref).sum(), (qc["condition"] == trt).sum()
r.kpis([
    (f"{n_ref} / {n_trt}", f"samples: {ref} / {trt}"),
    (f"{cells_after:,}", f"cells after QC, of {cells_before:,}"),
    (ann.loc[~ann["cell_type"].isin(excluded), "cell_type"].nunique(), "cell types"),
    (f"{int(de_sum['up'].sum())} / {int(de_sum['down'].sum())}", f"clean DE hits up / down in {trt}, all cell types"),
    (len(conc), "concordant ligand-receptor changes"),
])

# ---------------------------------------------------------------- summary
r.h2("Summary")
r.md(prm.summary)

# ---------------------------------------------------------------- design
r.h2("Study design")
r.md(prm.design)
r.table(qc[["biosample", "condition", "cells_before", "cells_after", "median_genes", "median_counts", "median_pct_mt"]],
        "Samples and cells. Medians are after QC. Source: `results/01_qc_cell_counts.tsv`.")
r.h3("Pipeline")
r.md(prm.pipeline)
r.md(f"Each step is a notebook. Sample-level tests use the model `{pb['design']}`.")

# ---------------------------------------------------------------- QC
r.h2("Input data and quality control")
r.md(f"""
{cells_after:,} of {cells_before:,} cells pass QC.

| Filter | Rule |
|---|---|
| Detected genes per cell | ≥ {qcfg['min_genes']} |
| Upper limit of genes | {qcfg['max_genes_quantile']:.0%} quantile of each sample |
| Mitochondrial counts | Median + {qcfg['mt_nmads']} MAD of each sample |
| Ribosomal counts | < {qcfg['max_pct_ribo']}% |
| Cells per gene | ≥ {qcfg['min_cells']} |
""")
r.md(prm.qc_notes)
r.figure(f"{P}/01_qc_violin_before.png", "QC metrics per sample, before filtering.")
r.figure(f"{P}/01_qc_violin_after.png", "QC metrics per sample, after filtering.")
r.table(qc[["biosample", "min_genes", "max_genes_quantile", "mt_outlier", "max_pct_ribo", "doublet", "mt_cutoff"]],
        "Cells removed by each filter. `mt_cutoff` is the mitochondrial limit, in %. Source: `results/01_qc_cell_counts.tsv`.",
        collapsed=True)
r.h3("QC bias by cell type")
b = removal.loc[prm.bias_cell_type]
r.md(f"""
> **{prm.bias_cell_type} results are not reliable.** QC removes {b[f'mean_{ref}']:.0%} of these cells in {ref} samples
> and {b[f'mean_{trt}']:.0%} in {trt} samples.
""")
r.md(prm.bias_notes)
r.table(removal.reset_index()[["MajorCellType", f"mean_{ref}", f"mean_{trt}", "pval", "fdr"]],
        "Fraction of cells removed by QC, mean of the samples. Cell types are the authors' labels. "
        "Source: `results/01_qc_removal_by_celltype_test.tsv`.")

# ---------------------------------------------------------------- integration and annotation
r.h2("Integration and cell types")
r.md(f"Harmony corrects the first {icfg['n_pcs']} principal components of {icfg['n_top_genes']:,} variable genes. "
     f"The batch key is `{icfg['harmony_key']}`.")
r.md(prm.integration_notes)
r.figure(f"{P}/02_umap_uncorrected.png", "UMAP before Harmony, by sample, batch and condition.")
r.figure(f"{P}/02_umap_harmony.png", "UMAP after Harmony, by sample, batch and condition.")
worst = ann.loc[ann["MajorCellType_majority_frac"].idxmin()]
r.md(f"""
The {len(ann)} Leiden clusters were labelled from CellTypist, marker genes and the authors' labels.

* **Agreement with the authors:** the lowest is {worst['MajorCellType_majority_frac']:.0%}, in *{worst['fine']}*.
* **Left out of the next steps:** {', '.join(excluded)}, {int(ann.loc[ann['cell_type'].isin(excluded), 'cells'].sum())} cells.
""")
r.md(prm.annotation_notes)
r.figure(f"{P}/03_umap_cell_type.png", "Annotated cell types.")
r.figure(f"{P}/03_dotplot_markers_by_cell_type.png", "Marker genes per cell type.")
r.table(ann[["fine", "cell_type", "cells", "median_genes", "ct_class_majority", "MajorCellType_majority", "MajorCellType_majority_frac"]],
        "Cluster annotation, with the CellTypist class and the authors' label. Source: `results/03_cluster_annotation_check.tsv`.",
        collapsed=True)

# ---------------------------------------------------------------- composition
r.h2("Cell-type composition")
fdr_c = cfg["composition"]["fdr"]
n_c = int((comp[["fdr_all", f"fdr_without_{dropped}"]].min(axis=1) < fdr_c).sum())
drop_text = ", ".join(cfg["composition"]["sensitivity_drop"]).lower()
rows = "\n".join(f"* **{ct}:** log2 ratio {c['log2_ratio_all']:.1f}, p = {c['pval_all']:.3f}, FDR = {c['fdr_all']:.2f}. "
                 f"Without {drop_text}, p = {c[f'pval_without_{dropped}']:.3f}."
                 for ct, c in comp.loc[prm.composition_focus].iterrows())
r.md(f"""
**Cell types at FDR < {fdr_c}: {n_c}.** The test uses arcsin-sqrt proportions.
It was repeated without {drop_text}, because dissection drives its size.

{rows}
""")
r.md(prm.composition_notes)
r.figure(f"{P}/04_stacked_proportions.png", "Cell-type proportions per sample.")
r.figure(f"{P}/04_proportions_by_condition.png", f"Proportions by condition, without {drop_text}. Each point is a sample.")
r.table(comp.reset_index(), f"Composition test, with and without {drop_text}. Source: `results/04_composition_test.tsv`.")

# ---------------------------------------------------------------- DE
r.h2("Differential expression")
r.md(f"""
Clean hits per cell type: {', '.join(f'{ct} {n}' for ct, n in clean.items() if n)}.

* Counts are summed per sample and cell type. PyDESeq2 fits `{pb['design']}`.
* A hit has padj < {pb['padj']} and |log2FC| ≥ {pb['lfc']}.
* A sample needs at least {pb['min_cells_per_sample']} cells of the type. A cell type needs {pb['min_samples_per_group']} samples per group.
* Not tested: {', '.join(sorted(set(ann['cell_type']) - set(de_sum.index) - set(excluded)))}.

Flagged genes stay in the tables but do not count as clean hits:

| Flag | Rule |
|---|---|
| `ambient` | ≥ {pb['ambient_fold']} times higher in {pb['ambient_source'].lower()}, or a known ambient gene |
| `other_type` | ≥ {pb['other_type_fold']} times higher in another cell type |
| `stress` | Immediate-early and heat-shock genes, linked to tissue dissociation |
| `technical` | rRNA overlap or library artefacts: {', '.join(f'*{g}*' for g in pb['technical_genes'])} |
""")
r.table(de_sum.reset_index().drop(columns="design"),
        "Hits per cell type. `up` and `down` are clean hits. `flagged_sig` are significant genes with a flag. "
        "Source: `results/05_de_summary.tsv`.")
r.figure(f"{P}/05_volcano_overview.png", "Volcano plots of the tested cell types. Grey open circles are flagged genes.")
r.md("Selected clean hits, with log2FC:\n\n"
     + "\n".join(f"* **{ct}:** {de_genes(ct, genes)}." for ct, genes in prm.highlight_genes.items()))
r.md(prm.de_notes)
for ct in prm.volcanos:
    r.figure(f"{P}/05_volcano_{slug(ct)}.png", f"{ct}: {trt} vs {ref}.", width="65%")
r.table(shared, "Genes significant in two or more cell types, flagged ones included. Source: `results/05_de_shared_genes.tsv`.",
        collapsed=True)

# ---------------------------------------------------------------- enrichment
r.h2("Gene set enrichment")
hall = "\n".join(f"| {ct} | {hallmark(ct, 1)} | {hallmark(ct, -1)} |" for ct in prm.hallmark_cell_types)
r.md(f"""
Hallmark sets at FDR < {enr['fdr']}:

| Cell type | Up in {trt} | Down in {trt} |
|---|---|---|
{hall}

* Method: preranked GSEA on the DESeq2 Wald statistic, {enr['permutations']:,} permutations, sets of {enr['min_size']} to {enr['max_size']} genes.
* Flagged genes are left out of the ranking.
* FDR is computed inside each cell type and library.
* Preranked GSEA ignores the correlation between genes. Its p-values can be too small.
""")
r.md(prm.enrichment_notes)
r.figure(f"{P}/06_hallmark_heatmap.png", "Hallmark NES per cell type. Stars mark FDR < 0.05.", width="80%")
r.figure(f"{P}/06_go_dotplot.png", "Top GO biological process terms per cell type.", width="85%")
r.h3("SenMayo senescence set")
top = senmayo.loc[senmayo["NOM p-val"].idxmin()]
sig = senmayo[senmayo["p_BH_cell_types"] < 0.05]
r.md(f"""
**The strongest result is in {top['cell_type']}:** NES {top['NES']:.2f}, p = {top['NOM p-val']:.4f}.

* p is {top['p_BH_cell_types']:.3f} after correction for the {len(senmayo)} cell types.
* Cell types below 0.05 after correction: {', '.join(sig['cell_type']) or 'none'}.
* Leading edge: {', '.join(f'*{g.capitalize()}*' for g in top['Lead_genes'].split(';'))}.
""")
r.figure(f"{P}/06_senmayo_nes.png", "SenMayo NES per cell type.", width="75%")
r.figure(f"{P}/06_senmayo_gsea_{slug(top['cell_type'])}.png", f"SenMayo running score, {top['cell_type']}.", width="50%")
r.table(senmayo[["cell_type", "NES", "NOM p-val", "p_BH_cell_types", "Tag %", "Lead_genes"]],
        "SenMayo GSEA. `p_BH_cell_types` is corrected across cell types for this report. Source: `results/06_senmayo_gsea.tsv`.")

# ---------------------------------------------------------------- senescence
r.h2("Senescence scores per cell")
st = sen.set_index(["score", "statistic", "cell_type"])
rows = "\n".join(f"* **{k[2]}, `{k[0]}`:** high-score cells go from {st.loc[k, f'mean_{ref}']:.1%} to {st.loc[k, f'mean_{trt}']:.1%} "
                 f"(p = {st.loc[k, 'pval']:.3f}, FDR = {st.loc[k, 'fdr']:.2f})." for k in map(tuple, prm.senescence_focus))
r.md(f"""
**Tests at FDR < {scfg['fdr']}: {int((sen['fdr'] < scfg['fdr']).sum())}.** The lowest FDR is {sen['fdr'].min():.2f}.

{rows}

* A high-score cell is above the {scfg['high_quantile']:.0%} quantile of the {ref} cells of its type.
* The GSEA and the SenMayo score use the same cells and gene set. They are not independent evidence.
* The SenePy signatures come mostly from other tissues. Treat them as exploratory.
""")
r.figure(f"{P}/07_frac_high_per_sample.png", "Fraction of high-score cells per sample, for the three scores.")
r.figure(f"{P}/07_scores_per_sample.png", "Mean score per sample and cell type.")
r.table(sen.dropna(subset=["pval"]).sort_values("pval")[["score", "statistic", "cell_type", f"mean_{ref}", f"mean_{trt}", "pval", "fdr", "n_samples"]],
        "Senescence tests, ten lowest p-values. Source: `results/07_senescence_tests.tsv`.", max_rows=10)

# ---------------------------------------------------------------- communication
r.h2("Cell-cell communication")
n_sig = cons[cons["specificity_rank"] <= ccfg["specificity_rank"]].groupby("biosample").size()
grp = qc.set_index("biosample")["condition"]
rng = {c: f"{n_sig[grp == c].min():,} to {n_sig[grp == c].max():,}" for c in (ref, trt)}
low = pairs.loc[pairs["pval"].idxmin()]
r.md(f"""
{len(conc)} of {len(lr):,} tested interactions are concordant: ligand and receptor change in the same direction.
One has padj < {ccfg['de_padj']} and the other has nominal p < {ccfg['de_pval']}.
""")
r.md(prm.communication_notes)
r.figure(f"{P}/08_de_interactions_top.png", f"Top {ccfg['n_top']} concordant interactions, from the pseudobulk DE.")
r.table(conc[["source", "target", "ligand_complex", "receptor_complex", "ligand_log2FoldChange", "ligand_padj",
              "receptor_log2FoldChange", "receptor_padj"]],
        "All concordant interactions. Source: `results/communication/de_interactions.tsv.gz`.", collapsed=True)
r.md(f"""
Significant interactions per sample: {rng[ref]} in {ref}, {rng[trt]} in {trt}.

* Pairs of cell types at FDR < 0.05: {int((pairs['fdr'] < 0.05).sum())}.
* Lowest p-value: {low['pval']:.3f}, for {low['pair'].replace('->', 'to')} (FDR = {low['fdr']:.2f}).
* The counts use the LIANA+ consensus of {len(ccfg['methods'])} methods, run in each sample.
* Ligand-receptor results are predictions from RNA. They do not show that signalling happens.
""")
r.figure(f"{P}/08_consensus_pair_counts.png", "Significant interactions per sender and receiver.")
r.figure(f"{P}/08_cellchat_differential.png", "CellChat difference between conditions. Cells are pooled, so this is descriptive.")

# ---------------------------------------------------------------- pseudotime
r.h2("Pseudotime and RNA velocity")
r.h3("Pseudotime")
fr = pt[pt.index.str.startswith("frac_")]
rows = "\n".join(f"* **{f[5:]}:** {v[f'mean_{ref}']:.0%} to {v[f'mean_{trt}']:.0%} of the lineage (p = {v['pval']:.3f}, FDR = {v['fdr']:.3f})."
                 for f, v in fr.iterrows())
r.md(f"""
Changes from {ref} to {trt}, in {len(vel_obs):,} cells:

{rows}
* **Median pseudotime:** {pt.loc['median_pseudotime', f'mean_{ref}']:.2f} to {pt.loc['median_pseudotime', f'mean_{trt}']:.2f} (p = {pt.loc['median_pseudotime', 'pval']:.2f}).
""")
r.md(prm.pseudotime_notes)
r.figure(f"{P}/09_umap_pseudotime.png", "Stage, pseudotime, condition and batch on the lineage UMAP.", width="85%")
r.figure(f"{P}/09_marker_trends.png", "Marker genes along pseudotime.", width="65%")
r.figure(f"{P}/09_pseudotime_by_sample.png", "Pseudotime per sample.")
r.table(pt.reset_index(), "Pseudotime tests. Source: `results/09_condition_test.tsv`.")
r.h3("RNA velocity")
v = vel.loc["median_velocity_pseudotime"]
r.md(f"""
**Spearman correlation with pseudotime: {rho('velocity_pseudotime'):.2f}** in the {cfg['velocity']['mode']} model,
{rho('dynamical_velocity_pseudotime'):.2f} in the dynamical model.

* Median velocity pseudotime: {v[f'mean_{ref}']:.2f} in {ref}, {v[f'mean_{trt}']:.2f} in {trt} (p = {v['pval']:.2f}).
""")
r.md(prm.velocity_notes)
r.figure(f"{P}/10_velocity_stream.png", "Velocity stream, velocity pseudotime and diffusion pseudotime.")
r.figure(f"{P}/10_velocity_stream_dynamical.png", "Dynamical model, shown as a check.", width="60%")
r.table(stages, "Medians per stage. Source: `results/10_velocity_by_stage.tsv`.")

# ---------------------------------------------------------------- interpretation
r.h2("Interpretation and limitations")
r.md(prm.interpretation)
r.md(prm.links)

r.appendix(
    outputs=[
        ("results/01_*.tsv", "Cells per sample, QC removal by cell type"),
        ("results/02_*.tsv, results/03_*.tsv", "Clusters, markers, annotation, cell-type counts"),
        ("results/04_*.tsv", "Proportions and composition test"),
        ("results/05_*.tsv, results/de/", "DE summary, shared genes, one DE table per cell type"),
        ("results/06_*.tsv, results/enrichment/", "GSEA results, SenMayo"),
        ("results/07_*", "Senescence scores per cell and tests"),
        ("results/08_*.tsv, results/communication/", "Ligand-receptor tables"),
        ("results/09_*, results/10_*", "Pseudotime and velocity"),
        ("data/*.h5ad", "Intermediate objects, not versioned"),
    ],
    env_files=prm.envs,
    config_files=["config.yaml"],
)
# The shared appendix describes Snakemake projects; this one has none.
r.body = [b.replace(" Snakemake builds one per rule with <code>--use-conda</code>.", " Each one is a Jupyter kernel.") for b in r.body]
r.write(OUT)
print(f"{OUT}: {r._fig} figures, {r._tab} tables, {os.path.getsize(OUT) / 1e6:.1f} MB")
