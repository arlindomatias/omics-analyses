"""HTML report for meta_analysis: DEGs of every DE project of the repository in one table.

Run through Snakemake (`script:` directive, rule `report`). Uses the figures in plots/ and the
tables in results/; every number is computed from them.
"""
import os
import sys

import pandas as pd

# Shared report module: <repository>/scripts/html_report.py (this script lives in scripts/meta/).
sys.path.insert(0, os.path.join(snakemake.scriptdir, ".."))  # noqa: F821
from html_report import Report  # noqa: E402
from annotation_snapshots import meta_snapshots  # noqa: E402

inp, out, cfg = snakemake.input, snakemake.output, snakemake.config  # noqa: F821
ds = cfg["datasets"]
treatments_text = "; ".join(f"{n}: {d.get('treatment', '?')}" for n, d in ds.items())
limma_ds = [n for n, d in ds.items() if d["method"].startswith("limma")]
rat_ds = [n for n, d in ds.items() if d["species"] != "Mus musculus"]
mouse_ds = [n for n, d in ds.items() if d["species"] == "Mus musculus"]

degs = pd.read_csv(inp.degs)
overlap = pd.read_csv(inp.overlap)
summaries = {name: pd.read_csv(path, sep="\t").iloc[0] for name, path in zip(ds, inp.summaries)}
design = pd.read_csv(inp.design, sep="\t")
conc_g = pd.read_csv(inp.conc_genes, sep="\t")
conc_s = pd.read_csv(inp.conc_sets, sep="\t")
ovl = pd.read_csv(inp.overlap_dir, sep="\t")
perm = pd.read_csv(inp.permutation, sep="\t")
lodo = pd.read_csv(inp.lodo, sep="\t")

gene_map = pd.read_csv(inp.gene_map, dtype=str)
ortho = cfg["orthologs"]
degs["label"] = degs["key_symbol"].fillna(degs["SYMBOL"])
n_genes = degs["key"].nunique() + int(degs["key"].isna().sum())
shared = degs[degs.n_datasets > 1]
n_shared = shared["key"].nunique()
max_n = int(degs["n_datasets"].max())

r = Report("Chemotherapy DEGs across datasets",
           subtitle="Meta-analysis · DEG table of every DE project in the repository",
           code_files=list(inp.code))

r.kpis([
    (len(ds), "datasets"),
    (f"{len(degs):,}", "rows, gene × dataset"),
    (f"{n_genes:,}", "distinct genes"),
    (n_shared, "genes that are DEGs in > 1 dataset"),
    (max_n, "most datasets for one gene"),
    (int(pd.read_csv(inp.meta, usecols=["meta_deg"])["meta_deg"].sum()), "meta DEGs, primary rule"),
])

# ---------------------------------------------------------------- summary
_meta_deg = int(pd.read_csv(inp.meta, usecols=["meta_deg"])["meta_deg"].sum())
r.h2("Summary")
r.md(f"""
* **{_meta_deg:,} genes** change consistently across the {len(ds)} datasets under the primary rule.
* {n_shared} of {n_genes:,} distinct genes are DEGs in more than one dataset.
* Gene-level correlations between datasets range from {conc_g['spearman_stat'].min():.2f} to {conc_g['spearman_stat'].max():.2f}.
""")

# ---------------------------------------------------------------- datasets
r.h2("Datasets and design")
links = [f"* **{name}**: [project report]({os.path.join('..', d['report'])})" for name, d in ds.items()]
r.md(f"""
This project asks two questions:

* **Do the datasets agree?** Concordance is measured before any pooling.
* **Which genes change consistently?** A random-effects meta-analysis answers this.

It fits no expression model. It reads the results that each DE project already reports.
They are `results/top_table.csv`, `results/de_summary.tsv` and the camera gene-set tables.
DEGs use the rule shared by every project: padj < 0.05 and |log2FC| > 0.5.

**Inclusion criteria**, decided on 2026-12-14:

* Rodent.
* Systemic chemotherapy vs vehicle. Intervention and rescue arms are out of scope.
  The aim is the effect of chemotherapy alone.
* Hippocampus or a hippocampal subregion.
* Gene-level data.
* At least 2 samples per group.

All {len(ds)} DE projects of the repository meet them.

**The design differs widely between datasets.** They differ in drug, species, sex, age, region, time after treatment
and platform. A pooled estimate is an average over heterogeneous exposures. It is not a single "chemobrain" signature.

{chr(10).join(links)}
""")
dcols = [c for c in ["dataset", "species", "treatment", "drug_class", "sex", "age", "region", "time_after",
                     "platform", "method", "n_per_group", "genes_tested", "deg_up", "deg_down"] if c in design]
r.table(design[dcols], "Design of each dataset. Source: `results/design_table.tsv`. DEGs come from each `de_summary.tsv`.")

# ---------------------------------------------------------------- power
power_path = getattr(inp, "power", None)
if power_path:
    pw = pd.read_csv(power_path, sep="\t")
    pa = pw[pw["expression_decile"].astype(str) == "all"].copy()
    r.h2("What each dataset could detect")
    lfc_cut = pa["lfc_cutoff"].iloc[0] if "lfc_cutoff" in pa else 0.5
    best = pa.sort_values("median_MDE_strict").iloc[0]
    worst = pa.sort_values("median_MDE_strict").iloc[-1]
    r.md(f"""
**"No DEG" is not "no effect".** Datasets without DEGs exclude large changes, not moderate ones.
Low-expressed genes could only be detected with very large changes everywhere.

| | Best dataset | Worst dataset |
|---|---|---|
| Median detectable log2FC, absolute | {best['median_MDE_strict']:.2f}, {best['dataset']} | {worst['median_MDE_strict']:.2f}, {worst['dataset']} |

* The share of genes with an MDE below the DEG cutoff of {lfc_cut} goes from {pa['frac_MDE_strict_below_lfc_cutoff'].max():.0%} down to {pa['frac_MDE_strict_below_lfc_cutoff'].min():.0%}.
* MDE is the smallest change a dataset could detect with 80% power, for each tested gene.
* `MDE = (z(1 - alpha/2) + z(0.8)) x SE`, where SE is the standard error of the log2FC.
  For limma, the moderated-t p-value implies the SE.
* The strict alpha is the largest raw p-value that reached padj < 0.05 in the dataset.
  It is Bonferroni when no gene did.
""")
    r.figure(inp.power_plot, "Median minimum detectable |log2FC| by expression decile, at strict alpha and 80% power. "
             f"Dashed line: the DEG cutoff {lfc_cut}.", width="70%", code=["power"])
    r.table(pa[[c for c in ["dataset", "n_per_group", "genes", "median_SE", "median_MDE_nominal",
                            "median_MDE_strict", "frac_MDE_strict_below_lfc_cutoff", "alpha_strict",
                            "alpha_strict_source"] if c in pa]],
            "Detectable effect per dataset. Values per expression decile are in `results/power.tsv`.", digits=3)

# ---------------------------------------------------------------- concordance
r.h2("Concordance between datasets")
pos = conc_g.sort_values("spearman_stat", ascending=False).iloc[0]
neg = conc_g.sort_values("spearman_stat").iloc[0]
cs_pair = conc_s[conc_s["row_type"] == "pair"]
cs_sum = conc_s[conc_s["row_type"] == "summary"]
n_cons = {r_["collection"]: int(r_["n_sets_p05_same_direction_ge3"]) for _, r_ in cs_sum.iterrows()}
n_ovl_sig = int((ovl["padj_BH"] < 0.05).sum())
r.md(f"""
**Weak or negative correlations mean that the datasets do not share a transcriptomic response.**
Read the pooled results below with that in mind.

The datasets are compared before pooling, without any cutoff:

* **Gene level:** Spearman correlation of the DE test statistic, over the genes tested in both datasets.
    * Range: {conc_g['spearman_stat'].min():.2f} to {conc_g['spearman_stat'].max():.2f}.
    * Highest pair: {pos['dataset_a']} and {pos['dataset_b']}, {pos['spearman_stat']:.2f}.
    * Lowest pair: {neg['dataset_a']} and {neg['dataset_b']}, {neg['spearman_stat']:.2f}.
* **Gene-set level:** Spearman correlation of signed camera scores, for KEGG and GO BP.
    * Scores come from `results/camera_*.csv` of each project.
    * Sets with nominal camera p < 0.05 in the same direction in at least 3 datasets:
      {", ".join(f"{k} {v}" for k, v in n_cons.items())}.
* **DEG overlap by direction:** {n_ovl_sig} of {len(ovl)} tests have padj < 0.05.
    * The pairs are up-up, down-down and discordant.
    * The test is hypergeometric, with BH over the whole table.
""")
r.figure(inp.conc_plot, "Spearman correlation between datasets. Left: DE statistic of the shared genes. Right: signed "
         "camera score of the shared KEGG sets.", width="90%", code=["concordance"])
r.table(conc_g.rename(columns={"spearman_stat": "Spearman stat", "stat_ci_low": "95% CI low",
                               "stat_ci_high": "95% CI high", "spearman_lfc": "Spearman log2FC"}),
        "Gene-level concordance for every pair, with bootstrap CI. Source: `results/concordance_genes.tsv`.", digits=3)
piv = cs_pair.pivot_table(index=["dataset_a", "dataset_b"], columns="collection", values="spearman_score").reset_index()
r.table(piv, "Gene-set-level concordance: Spearman of the signed camera scores. Source: `results/concordance_sets.tsv`.",
        digits=3)
r.table(ovl[ovl["n"] > 0].sort_values("p_value"), "DEG overlap by direction, pairs with at least one shared DEG. "
        "Every test is in `results/overlap_directional.tsv`.", digits=3, collapsed=True)

# ---------------------------------------------------------------- signatures
sig_meta_path = getattr(inp, "sig_meta", None)
if sig_meta_path:
    sm_ = pd.read_csv(sig_meta_path, sep="\t")
    se_ = pd.read_csv(inp.sig_effects, sep="\t")
    bio = sm_[sm_["class"] != "control"] if "class" in sm_ else sm_[~sm_["signature"].str.endswith("_control")]
    ctrl = sm_[~sm_.index.isin(bio.index)]
    n_sig = int((bio["padj"] < 0.05).sum())
    lowest = bio.sort_values("p_knha").iloc[0]
    strong = se_[(se_["p"] < 0.05) & ~se_["signature"].str.endswith("_control")]
    r.h2("Pre-specified gene signatures")
    r.md(f"""
**{n_sig} of {len(bio)} signatures** have padj < 0.05. Single-dataset effects exist, but they do not replicate.

* The lowest p is {lowest['signature']}: pooled g {lowest['g']:.2f}, p {lowest['p_knha']:.2g}.
* {len(strong)} dataset-level effects reach p < 0.05. Datasets: {", ".join(sorted(set(strong["dataset"]))) or "none"}.

**Signatures.** They were chosen before looking at the data. They are relevant to chemotherapy-induced cognitive impairment:
senescence, microglial activation, reactive astrocytes, myelin, neurogenesis and interferon response.
Ribosomal and OXPHOS genes are technical controls. The lists are in `data/signatures.tsv`.

**Method:**

* Each sample gets the mean z-score of the log expression of the signature genes.
* Genes are matched across species by key. A signature needs at least 5 genes in a dataset.
* The group difference is a standardized effect, Hedges g. It comes from the model of each project, with its covariates.
* A random-effects model combines the datasets, with Knapp-Hartung and BH over the {len(bio)} biological signatures.
* There are few tests and no gene-level cutoff. This is more sensitive than DEG overlap.

**Sources.** The `source` column of `data/signatures.tsv` has the exact source of every list.

| Signature | Source | Status |
|---|---|---|
| SenMayo | `SAUL_SEN_MAYO` | Complete published set |
| Interferon-alpha, OXPHOS | Hallmark | Complete published set |
| Oligodendrocyte markers | `LEIN_OLIGODENDROCYTE_MARKERS`, Lein et al. 2007 | Complete published set |
| Ribosomal-protein control | `WP_CYTOPLASMIC_RIBOSOMAL_PROTEINS` | Complete published set |
| Astrocytes: pan-reactive, A1, A2 | Liddelow et al. 2017, Extended Data Fig. 12a | Published gene lists |
| Disease-associated microglia, DAM | Curated subset | **Exploratory** |
| Homeostatic microglia | Curated subset | **Exploratory** |
| Neurogenesis | Curated subset | **Exploratory** |

* The complete sets are mouse gene sets from MSigDB, v2026.2.Mm.
* The three curated subsets were not checked against the supplementary tables of their papers.
  Table S3 of Keren-Shaul et al. 2017 could not be downloaded.
""")
    r.figure(inp.sig_plot, "Hedges g with 95% CI for each signature and dataset, and the pooled random-effects "
             "estimate. The shaded block holds the technical controls.", width="85%", code=["signatures"])
    cols = [c for c in ["signature", "k", "n_genes", "g", "ci_lb", "ci_ub", "p_knha", "padj", "I2", "n_same_sign"]
            if c in sm_]
    r.table(sm_[cols], "Random-effects meta-analysis of the signatures. Source: `results/signature_meta.tsv`. "
            "Effects per dataset are in `results/signature_effects.tsv`.", digits=3)

# ---------------------------------------------------------------- deconvolution
dc_path = getattr(inp, "deconv_props", None)
if dc_path:
    dprop = pd.read_csv(dc_path, sep="\t")
    dval = pd.read_csv(inp.deconv_val, sep="\t")
    dtest = pd.read_csv(inp.deconv_tests, sep="\t")
    dc = cfg["deconvolution"]
    ref_name = os.path.basename(dc["reference_project"])
    allv = dval[dval["cell_type"] == "ALL"]
    sim_all = allv[allv["kind"] == "simulated"]
    pb_all = allv[allv["kind"] == "pseudobulk"]
    ctv = dval[(dval["kind"] == "simulated") & (dval["cell_type"] != "ALL")]
    med_r = ctv.groupby("cell_type")["r"].median().sort_values()
    weak = "; ".join(f"{c}, median r {v:.2f}" for c, v in med_r.head(3).items())
    tt = dtest.dropna(subset=["p_value"])
    n_bh = int((tt["padj"] < 0.05).sum())
    n_nom = int((tt["p_value"] < 0.05).sum())
    key_types = ["Endothelial", "Microglia", "Neuron", "Oligodendrocyte", "Astrocyte"]
    kt = dtest[dtest["cell_type"].isin(key_types)].copy()
    kt["diff_pp"] = 100 * kt["diff"]
    kt["control_%"] = 100 * kt["mean_control"]
    kt["treated_%"] = 100 * kt["mean_treated"]
    cols = ["dataset", "cell_type", "control_%", "treated_%", "diff_pp", "p_value", "padj"]
    r.h2("Cell-type deconvolution")
    r.md(f"""
**{n_bh} of {len(tt)} tests** of treated vs control proportions have BH < 0.05.
{n_nom} have nominal p < 0.05. Chance alone gives about {0.05 * len(tt):.1f}. The test is Welch t.

Bulk differences can come from cell composition or from dissection. They need not be expression changes inside cells.
Every dataset was therefore deconvolved.

**Method:**

* Non-negative least squares fits each sample against a reference.
* The reference is the {ref_name} scRNA-seq, from cells of the PBS, unstimulated group.
* Cell types: {", ".join(dc["cell_types"])}. Choroid plexus and ependymal cells are excluded.
* Markers: the top {dc["markers"]["n_per_type"]} genes per cell type, by log2 ratio to the other types.
  They need CPM of at least {dc["markers"]["min_cpm"]} and a log2 ratio of at least {dc["markers"]["min_log2fc"]}.
* The fit uses the genes each dataset shares with the reference, matched by key.
  Rat genes go through 1:1 orthologs, so rat datasets have fewer markers for some types.
* The mean UMIs per cell of each type convert mRNA fractions to cell fractions. They sum to 1.
* For {ref_name} itself, the reference is rebuilt without the sample being estimated.

**Validation:**

| Input | Pooled r with the true fractions | RMSE |
|---|---|---|
| Simulated mixtures | {sim_all["r"].min():.2f} to {sim_all["r"].max():.2f} | {sim_all["rmse"].min():.3f} to {sim_all["rmse"].max():.3f} |
| {ref_name} pseudobulk | {pb_all["r"].min():.2f} to {pb_all["r"].max():.2f} | See `results/deconvolution_validation.tsv` |

* Ranges are across the gene universes of the datasets.
* Each held-out PBS sample gave {dc["validation"]["n_mixtures"]} mixtures x {dc["validation"]["mixture_cells"]} cells.
  Cell-type proportions are Dirichlet. The reference excludes that sample.
* Weakest cell types: {weak}.
""")
    r.figure(inp.deconv_plot, "A: simulated mixtures, true vs estimated cell fraction. B: estimated composition of "
             "every sample. C: treated minus control in percentage points.", width="95%", code=["deconvolution"])
    r.table(kt[cols].sort_values(["cell_type", "dataset"]), "Estimated cell fractions of the main cell types, in %, "
            "control vs treated. Every cell type is in `results/deconvolution_tests.tsv`.", digits=3)
    r.md("""
**Caveats of the deconvolution:**

* **Absolute fractions are biased. Only the contrast between groups is informative.**
  Dissociation depletes neurons and enriches glia and endothelial cells. The bulk datasets are mostly neuronal tissue.
* **There is one reference.** It is a cell suspension of whole hippocampus from a cisplatin study.
  The mice are female C57BL/6J, 9 weeks old.
* **Rat datasets use mouse markers** through 1:1 orthologs, with fewer markers per type.
* **The reference has no thalamic or other neighbouring-tissue cell types.**
  The closest hippocampal types absorb a punch that includes neighbouring tissue.
  This matters for the GSE295281 punches, whose composition axis is thalamic vs hippocampal markers.
  Estimated composition cannot separate a real tissue change from a different dissection.
* **Groups are small**, with 2 to 10 samples each. Proportions are compositional, so a rise of one type lowers the others.
""")

# ---------------------------------------------------------------- DEG table
r.h2("DEG table")
n_no_entrez = int(degs["ENTREZID"].isna().sum())
n_no_ens = int(degs["ENSEMBL"].isna().sum())
r.md(f"""
{n_shared} genes are DEGs in more than one dataset.

`results/all_degs.csv` has one row per gene and dataset where the gene is a DEG.
A gene that is a DEG in two datasets has two rows.

| Column | Content |
|---|---|
| `SYMBOL`, `ENTREZID`, `ENSEMBL` | Identifiers. {n_no_entrez} rows have no Entrez ID and {n_no_ens} have no Ensembl ID |
| `dataset`, `species`, `contrast`, `method` | Origin of the row |
| `deg_criterion`, `direction` | DEG rule and direction |
| `log2FoldChange` | Fold change of the DEG rule: apeglm-shrunken for DESeq2, logFC for limma |
| `stat`, `stat_type`, `pvalue`, `padj` | Test results |
| `key`, `key_symbol` | Cross-dataset identifier |
| `n_datasets`, `datasets` | Where the gene is a DEG |
""")
r.figure(inp.deg_counts, "DEGs per dataset, by direction.", width="60%")
r.figure(inp.shared_lfc, "log2FC of the genes that are DEGs in more than one dataset. Blank = not a DEG there.",
         width="55%")

# ---------------------------------------------------------------- gene matching
r.h2("Matching genes across datasets and species")
status_names = {
    "ensembl": "own Ensembl ID", "symbol": "symbol → one Ensembl ID",
    "alias": "outdated symbol (alias) → one Ensembl ID",
    "ortholog_1to1": "1:1 mouse ortholog",
    "ortholog_1to1_symbol": "1:1 ortholog re-keyed by symbol (Compara mouse ID in no mouse dataset)",
    "ambiguous_symbol": "symbol → several Ensembl IDs",
    "no_ensembl": "symbol without Ensembl ID", "not_1to1": "only 1:n or n:m orthologs",
    "no_ortholog": "no mouse ortholog", "duplicate_key": "key shared by several genes",
}
st = (gene_map.groupby(["dataset", "map_status"]).size().unstack(fill_value=0)
      .reindex(index=list(ds), fill_value=0))
st = st[[c for c in status_names if c in st.columns]]
st.insert(0, "genes tested", st.sum(axis=1))
st.insert(1, "with key", gene_map.dropna(subset=["key"]).groupby("dataset").size().reindex(list(ds)))
st = st.rename(columns=status_names).reset_index()
keys = {d: set(gene_map.loc[(gene_map.dataset == d) & gene_map.key.notna(), "key"]) for d in ds}
n_all = len(set.intersection(*keys.values()))
r.md(f"""
{n_all:,} keys are tested in all {len(ds)} datasets.

Every tested gene gets a `key`, the Ensembl gene ID of the mouse gene. The map is `results/gene_map.csv`.

* **Mouse genes** use their own Ensembl ID. Symbol tables are mapped through `org.Mm.eg.db`.
  Aliases are used only when unique.
* **Rat genes** use their 1:1 mouse ortholog, `ortholog_one2one`, from Ensembl Compara release {ortho['release']}.
* Sometimes the Compara mouse ID is in no mouse dataset.
  The rat gene then takes the key of the mouse gene with the same symbol.
* Genes without a unique key are not matched.
""")
r.table(st, "Genes tested per dataset and how they got their key.", digits=0)

# ---------------------------------------------------------------- random-effects meta-analysis
r.h2("Random-effects meta-analysis")
meta = pd.read_csv(inp.meta)
mcfg = cfg["meta"]
rep_ = mcfg.get("replication", {})
kc = meta["k"].value_counts().sort_index()
k_text = ", ".join(f"{n:,} in {k}" for k, n in kc.items())
md_ = meta[meta["meta_deg"].astype(bool)]
n_up, n_down = int((md_.direction == "up").sum()), int((md_.direction == "down").sum())
n_knha = int((meta["padj_knha"] < mcfg["padj"]).sum())
n_z = int(meta["meta_deg_z"].astype(bool).sum())
n_padj_z = int((meta["padj"] < mcfg["padj"]).sum())
obs = perm[perm["perm"] == 0].iloc[0]
null = perm[perm["perm"] > 0]
z_null_mean, z_null_max = null["meta_deg_z"].mean(), int(null["meta_deg_z"].max())
p_null_mean, p_null_max = null["meta_deg_primary"].mean(), int(null["meta_deg_primary"].max())
fdr_z = z_null_mean / obs["meta_deg_z"] if obs["meta_deg_z"] else float("nan")
dom = int((md_["max_weight"] >= 0.5).sum()) if len(md_) else 0
limma_txt = ", ".join(limma_ds)
r.md(f"""
**{len(md_):,} meta DEGs** pass the primary rule: {n_up} up and {n_down} down.

**Model:**

* {len(meta):,} genes are tested in at least {mcfg['min_datasets']} datasets: {k_text} datasets.
* A **random-effects model** combines the unshrunk `log2FoldChange` and standard error of each dataset.
  It is `metafor::rma`, with τ² by {mcfg['method']}.
* For the limma datasets, the standard error is rescaled. A normal z then reproduces their moderated-t p-value.
  They are {limma_txt}.
* The DEG lists of the projects use the apeglm-shrunken log2FC of DESeq2.
  The meta-analysis needs the unshrunk estimate that goes with its standard error.

**Primary rule**, decided on 2026-12-14. A **meta DEG** meets all three conditions:

* padj_knha < {mcfg['padj']}. This is the Knapp-Hartung test, `pvalue_knha`, with BH over the analysed genes.
  It accounts for the uncertainty of τ² with so few studies.
* |pooled log2FC| > {mcfg['lfc']}.
* **Replication**: at least {rep_.get('min_studies', 2)} datasets have nominal p < {rep_.get('p', 0.05)} and the sign of the pooled effect.

**Comparison of rules:**

| Rule | Observed genes | Mean under the permutation null | Maximum under the null |
|---|---|---|---|
| Primary | {int(obs['meta_deg_primary'])} | {p_null_mean:.1f} | {p_null_max} |
| Former z-test, no replication | {int(obs['meta_deg_z'])} | {z_null_mean:.1f} | {z_null_max} |

* The z rule has an empirical false-replication rate of about {fdr_z:.0%}.
* **Permutation null:** {len(null)} permutations, in `results/meta_permutation.tsv`.
  The log2FC/SE pairs of each dataset are shuffled among genes of similar SE.
  This keeps the signal of every dataset but breaks cross-study gene matching.
  Observed and null counts in the table use the same estimator.
* {n_knha:,} genes have padj_knha < {mcfg['padj']} at any effect size.
* The full z rule, `meta_deg_z`, gives {n_z:,} genes. {n_padj_z:,} have z padj < {mcfg['padj']} at any effect size.
* **Leave one dataset out:** the table below counts meta DEGs when each dataset is dropped.
  Source: `results/meta_lodo.tsv`.
""" + (f"* {dom} of the {len(md_)} meta DEGs get at least half of their weight from one dataset. See `max_weight`.\n"
       if len(md_) else ""))
if len(md_) == 0:
    interp = ("No gene passes the primary rule. These studies are small and heterogeneous. Gene-level changes that "
              "are consistent across chemotherapy regimens are not detectable.")
else:
    interp = (f"{len(md_)} genes pass the primary rule. Check `max_weight` and the leave-one-out columns before "
              "reading them as shared responses.")
interp += (f" The permutation null produces on average {fdr_z:.0%} as many z-rule genes as observed. "
           "That list is a ranking of candidates, not a list of replicated genes." if obs["meta_deg_z"] else "")
r.md(f"**Interpretation.** {interp}")
r.table(lodo, "Meta DEGs when each dataset is left out. `dropped` names it and `none` = all datasets. Both rules "
        "use the vectorised estimator of the permutations.", digits=0)
r.figure(inp.meta_volcano, "Pooled log2FC and Knapp-Hartung p-value of every analysed gene. Dashed lines: the "
         "|log2FC| cutoff and the p-value of the last gene at padj_knha < " + str(mcfg["padj"]) + ".", width="60%")
forest_txt = (f"The {min(int(mcfg['forest_top_n']), len(md_))} meta DEGs with the smallest p" if len(md_)
              else f"The {int(mcfg['forest_top_n'])} top-ranked genes. None is a meta DEG")
r.figure(inp.meta_forest, forest_txt + ". Points: log2FC ± 95% CI in each dataset. Diamond: pooled estimate.",
         width="65%")
top_cols = ["key_symbol", "k", "estimate", "ci_lb", "ci_ub", "pvalue_knha", "padj_knha", "pvalue", "padj",
            "n_replicating", "max_weight", "I2", "deg_in"]
r.table(meta.nsmallest(30, "pvalue_knha")[top_cols].rename(columns={"key_symbol": "gene", "estimate": "pooled log2FC"}),
        "The 30 top-ranked genes by Knapp-Hartung p. `results/meta_random_effects.csv` has every gene, with "
        "log2FC/SE per dataset, heterogeneity and leave-one-out columns.", digits=3, collapsed=True)

# ---------------------------------------------------------------- limitations
r.h2("Limitations")
r.md(f"""
* **Heterogeneous exposures.** The datasets differ in drug, species, sex, age, region, time and platform.
  Pooled values average over them.
* **Small studies.** "No DEG" means that large changes are excluded. Moderate changes may exist.
* **Different inputs.** {limma_txt} use limma on normalized tables. The others use DESeq2 on counts.
* **Composition.** Bulk and pseudobulk changes can come from cell composition or dissection.
  The deconvolution cannot fully separate them.
* **Three signatures are exploratory.** They are DAM, homeostatic microglia and neurogenesis.
""")

# ---------------------------------------------------------------- appendix
r.appendix(
    outputs=[
        ("results/gene_map.csv", "Every tested gene of every dataset with its cross-dataset key"),
        ("results/all_degs.csv", "DEGs of every dataset, one row per gene × dataset"),
        ("results/design_table.tsv", "Design of each dataset"),
        ("results/concordance_genes.tsv", "Gene-level concordance between datasets"),
        ("results/concordance_sets.tsv", "Gene-set-level concordance of camera scores"),
        ("results/overlap_directional.tsv", "DEG overlap by direction, hypergeometric test, BH"),
        ("results/pairwise_overlap.csv", "Pairwise DEG overlap ignoring direction, former table"),
        ("results/meta_random_effects.csv", "Random-effects meta-analysis of every gene in >= min_datasets datasets"),
        ("results/meta_permutation.tsv", "Permutation null of the meta-analysis"),
        ("results/power.tsv", "Minimum detectable |log2FC| per dataset and expression decile"),
        ("results/signature_scores.tsv", "Signature score of every sample"),
        ("results/signature_effects.tsv", "Signature effect per dataset, Hedges g"),
        ("results/signature_meta.tsv", "Random-effects meta-analysis of the signatures"),
        ("results/deconvolution_proportions.tsv", "Estimated cell-type proportions per sample"),
        ("results/deconvolution_validation.tsv", "Deconvolution validation, simulated mixtures and pseudobulk"),
        ("results/deconvolution_tests.tsv", "Treated vs control cell-type proportions"),
        ("plots/deconvolution.png", "Deconvolution validation, composition and group differences"),
        ("results/meta_lodo.tsv", "Leave-one-dataset-out meta-analysis"),
        ("plots/concordance.png", "Concordance heatmaps"),
        ("plots/meta_volcano.png", "Meta-analysis volcano"),
        ("plots/meta_forest.png", "Forest plot of the top meta DEGs"),
        ("plots/deg_counts.png", "DEGs per dataset"),
        ("plots/shared_degs_lfc.png", "log2FC of the shared DEGs"),
        ("reports/sessionInfo.txt", "R session of the table step"),
        ("reports/sessionInfo_metafor.txt", "R session of the meta-analysis"),
    ],
    env_files=list(inp.envs),
    config_files=[inp.config],
    session_file=list(inp.session),
    snapshots=meta_snapshots(cfg, list(inp.session)),
)
r.write(out.html)
