"""HTML report for a two-colour microarray project: arrays → normalization → QC → limma → GSEA → STRING.

Run through Snakemake (`script:` directive, rule `report`). Dataset-specific prose comes from
`snakemake.params`; numbers are computed from results/ (never hard-coded); figures come from plots/.
"""
import glob
import os
import sys

import pandas as pd

# Shared report module: <repository>/scripts/html_report.py (this script lives in scripts/microarray/).
sys.path.insert(0, os.path.join(snakemake.scriptdir, ".."))  # noqa: F821
from html_report import Report  # noqa: E402

inp, out, prm = snakemake.input, snakemake.output, snakemake.params  # noqa: F821
cfg = snakemake.config  # noqa: F821
P = "plots"
contrasts = list(cfg["contrasts"])
primary = cfg["primary_contrast"]
ref = cfg["groups"]["reference"]
desc = cfg["groups"].get("descriptions", {})
padj_cut, lfc_cut = float(cfg["de"]["padj"]), float(cfg["de"]["lfc"])
fallback_cut = float(cfg["de"].get("pvalue_fallback", 0.01))


def read(path, sep=","):
    try:
        return pd.read_csv(path, sep=sep)
    except (pd.errors.EmptyDataError, FileNotFoundError):
        return pd.DataFrame()


coldata = read(inp.coldata)
arrays = read(inp.arrays, "\t")
summary = read(inp.summary, "\t")
filt = read(inp.filter_summary, "\t")
geo_check = read(inp.geo_check, "\t")
f_test = read(inp.f_test)
tables = {k: read(f) for k, f in zip(contrasts, inp.tables)}
go = {k: read(f) for k, f in zip(contrasts, inp.go)}
kegg = {k: read(f) for k, f in zip(contrasts, inp.kegg)}
string, nodes, edges = read(inp.string), read(inp.nodes), read(inp.edges)


# Same rule as deg_criterion() in 00_common.R
def criterion(tt):
    if len(tt) and (tt["padj"] < padj_cut).any():
        return "padj", padj_cut
    return "pvalue", fallback_cut


def hits(tt):
    col, cut = criterion(tt)
    return tt[(tt[col] < cut) & (tt["log2FoldChange"].abs() > lfc_cut)]


def sig(df, col="p.adjust"):
    return df[df[col] < 0.05] if len(df) and col in df else df.iloc[0:0]


def rule_text(tt):
    col, cut = criterion(tt)
    return f"FDR < {cut:g}" if col == "padj" else f"unadjusted p < {cut:g} , exploratory because no probe has FDR < {padj_cut:g}"


degs = {k: hits(tables[k]) for k in contrasts}
n_any = int((f_test["padj"] < padj_cut).sum()) if len(f_test) else 0
tested = len(tables[contrasts[0]])
dupcor = float(summary["duplicate_correlation"].iloc[0]) if len(summary) else float("nan")

r = Report(prm.title, subtitle=prm.subtitle, code_files=list(inp.code))
r.kpis([(len(coldata), "arrays, one per slide"), (f"{tested:,}", "probes tested")]
       + [(f"{len(degs[k]):,}", f"DE probes {k}") for k in contrasts]
       + [(f"{n_any:,}", f"F-test FDR < {padj_cut:g}")])

# ---------------------------------------------------------------- summary
r.h2("Summary")
r.md(f"""
* DE probes per contrast: {", ".join(f"{k} **{len(degs[k]):,}**" for k in contrasts)}.
* **{n_any:,}** of {tested:,} probes differ between any of the groups, at F-test FDR < {padj_cut:g}.
* {"Exploratory rule, unadjusted p, used for: " + ", ".join(k for k in contrasts if criterion(tables[k])[0] == "pvalue") + "." if any(criterion(tables[k])[0] == "pvalue" for k in contrasts) else "Every contrast uses the FDR rule."}
""")

# ---------------------------------------------------------------- design
r.h2("Study design")
r.md(prm.design)
groups = coldata["group"].value_counts()
r.md("\n".join(f"* **{g}**, {desc.get(g, '')}: {groups.get(g, 0)} arrays." for g in cfg["groups"]["levels"]))
r.h3("The paper")
r.md(prm.paper)
r.md(prm.paper_analysis)
r.h3("GEO samples and slides")
r.md(prm.geo_note)
if len(arrays):
    shown = arrays[["label", "group", "sample_id", "partner_gsm", "partner_identical", "slide"]].rename(
        columns={"sample_id": "GSM (spot 1)", "partner_gsm": "GSM (spot 2)",
                 "partner_identical": "same .gpr file"})
    n_same = int(arrays["partner_identical"].fillna(False).astype(bool).sum())
    r.md(f"In this series **{n_same} of {len(arrays)}** slide pairs point to byte-identical GenePix files. "
         "`prepare` checks this.")
    r.table(shown, "Arrays used. One row per slide. The second GSM of each slide is not read again.",
            collapsed=True)

r.h3("Pipeline")
r.md(f"""
1. **prepare**: reads the GenePix files of the {len(coldata)} slides from `$DATA`, and the GEO SOFT file.
    * `.gpr` values: median foreground and local background.
    * SOFT values: titles, platform table and authors' values.
    * Annotation: platform RefSeq → Entrez ID and symbol, with `{cfg['enrichment']['orgdb']}`.
      An exact gene-name match is the fallback.
    * Spots flagged by GenePix, flag ≤ {cfg['arrays']['flag_cutoff']}, get weight 0.
2. **differential**: normalizes, filters and tests.
    * Background correction: `{cfg['arrays']['background']}`, offset {cfg['arrays']['background_offset']}.
    * Normalization: `{cfg['arrays']['within']}` within arrays and `{cfg['arrays']['between']}` between arrays.
    * Model: limma fit of M with `~ 0 + group`. Duplicate spots enter through `duplicateCorrelation`.
    * Tests: one contrast per time point with `contrasts.fit` and `eBayes(robust = TRUE)`, and an F-test across them.
3. **kegg_annotation**: downloads the KEGG gene-pathway table for `{cfg['enrichment']['organism_kegg']}` once into `cache/kegg/`.
4. **enrichment**: GSEA of GO and KEGG per contrast on the moderated t. pathview and STRING run for `{primary}`.
5. **report**: this page.
""")

# ---------------------------------------------------------------- normalization
r.h2("Normalization")
r.md(f"""
A difference in M between groups is a log2 fold change between groups.

* **M = log2(sample / reference)** for each spot.
* **A = average log2 intensity** of the two channels.
* The reference is the same RNA pool on every slide, so it cancels.
* Print-tip loess removes dye-specific bias. It fits one curve per printing block.
  This flattens trends in M that depend on intensity or print tip.
""")
r.figure(f"{P}/ma_arrays.png", "M vs A per array. Top: before normalization. Bottom: after. The line is a loess fit.")
r.figure(f"{P}/boxplot_M.png", "Distribution of M per array before and after normalization.")

r.h3("Probe filter")
r.md(f"""
The array has empty spots. Their intensity is the background level. A probe is kept when it meets all three rules:

* Its A is above the {cfg['filter']['empty_quantile']:.0%} quantile of the empty spots.
  This must hold in at least {cfg['filter']['min_samples']} arrays, the size of the smallest group.
* It is spotted {cfg['arrays']['ndups']} times.
* It has an Entrez ID.
""")
r.table(filt, "Probes left after each filter.")
r.figure(f"{P}/intensity_filter.png", "Intensity of gene probes and empty spots, with the threshold.")

r.h3("Duplicate spots and agreement with the authors' values")
r.md(f"""
The two spots of each probe are strongly correlated. The consensus correlation from limma is **{dupcor:.2f}**.
The fit uses it, so each probe counts once per array. The two spots add precision.
""")
r.figure(f"{P}/duplicate_spots.png", "M of spot 1 vs spot 2 of each probe, per array.")
if len(geo_check):
    r.md(f"""
Our probe-level M agrees with the authors' LOWESS-normalized values.

* Pearson r is **{geo_check['pearson'].min():.2f} to {geo_check['pearson'].max():.2f}** across arrays.
* Our value is the mean of the two spots. Theirs is GEO VALUE, averaged over the two GSMs of the slide.
* The two GSMs of a slide, spot 1 vs spot 2, correlate at
  {geo_check['spot_replicates_pearson'].min():.2f} to {geo_check['spot_replicates_pearson'].max():.2f}.
""")
    r.table(geo_check.drop(columns=["sample_id"]), "Correlation with the GEO VALUE column per array.",
            collapsed=True)

# ---------------------------------------------------------------- QC
r.h2("Quality control")
r.figure(f"{P}/pca.png", "PCA of probe-level M, 500 most variable probes.")
r.figure(f"{P}/sample_distances.png", "Euclidean distances between arrays.", code=["sample_distances"])
r.figure(f"{P}/mean_variance.png", "Residual standard deviation vs average intensity, from limma `plotSA`.")

# ---------------------------------------------------------------- DE
r.h2("Differential expression")
r.md(f"""
**{n_any:,}** probes have F-test FDR < {padj_cut:g}. The F-test asks whether a probe differs between any groups.

* Each time point is compared with the untreated controls.
* A probe is DE when it passes the FDR cutoff **and** |log2FC| > {lfc_cut:g}, a {2 ** lfc_cut:g}-fold change.
* A contrast with no probe at FDR < {padj_cut:g} uses unadjusted p < {fallback_cut:g} instead.
* Positive log2FC means higher after cyclophosphamide.
""")
keep_cols = ["contrast", "comparison", "arrays", "probes_tested", "deg_criterion", "deg_cutoff", "deg_up",
             "deg_down", "genes_up", "genes_down", "padj_only"]
r.table(summary[[c for c in keep_cols if c in summary]], "DE summary per contrast. `padj_only` = probes at FDR < "
        f"{padj_cut:g}, any fold change.")
r.figure(f"{P}/deg_counts.png", "DE probes per contrast.")
r.figure(f"{P}/MAplot.png", "MA plots of the contrasts.")
r.figure(f"{P}/pvalue_histogram.png", "P-value distributions. A peak near 0 indicates signal.",
         code=["pvalue_histogram"])
r.figure(f"{P}/deg_overlap.png", "DE probes shared between time points.")
r.figure(f"{P}/logfc_heatmap.png", "log2FC across time points of the probes DE in at least one contrast.")
r.figure(f"{P}/heatmap.png", "Centred M of the top F-test probes on every array.")

cols = ["label", "probe_id", "gene_name", "log2FoldChange", "AveExpr", "stat", "pvalue", "padj"]
for k in contrasts:
    tt, d = tables[k], degs[k]
    r.h3(f"{k} vs {ref}")
    up, down = int((d["log2FoldChange"] > 0).sum()), int((d["log2FoldChange"] < 0).sum())
    r.md(f"**{up} up** and **{down} down** probes, from {d['gene_id'].nunique()} genes.\n\n"
         f"* Time point: {desc.get(k, k)}.\n* DE rule: {rule_text(tt)}, and |log2FC| > {lfc_cut:g}.")
    r.figure(f"{P}/volcano_{k}.png", f"Volcano plot, {k} vs {ref}.", code=["volcano"])
    for name, part in (("up", d[d["log2FoldChange"] > 0]), ("down", d[d["log2FoldChange"] < 0])):
        if len(part):
            r.table(part.sort_values("pvalue")[[c for c in cols if c in part]].rename(columns={"label": "gene"}),
                    f"Top {min(15, len(part))} {name}-regulated probes, {k}.", max_rows=15)

r.h3("Genes highlighted by the paper")
r.figure(f"{P}/marker_genes.png", "M per array of the immune genes discussed in the paper. Only genes on the array and kept are shown.")

# ---------------------------------------------------------------- enrichment
r.h2("Gene set enrichment, GSEA")
r.md("""
Positive NES means the set is shifted up after cyclophosphamide.

* Genes are ranked by the limma moderated t, for every contrast.
* Each Entrez ID uses one probe, the one with the largest |t|.
* clusterProfiler tests GO BP, CC and MF, and KEGG. Adjustment is BH and the seed is fixed.
""")
rows = []
for k in contrasts:
    g, kk = sig(go[k]), sig(kegg[k])
    rows.append({"contrast": k, "GO terms": len(g), "GO up": int((g["NES"] > 0).sum()) if len(g) else 0,
                 "KEGG pathways": len(kk), "KEGG up": int((kk["NES"] > 0).sum()) if len(kk) else 0})
r.table(pd.DataFrame(rows), "Significant sets per contrast, p.adjust < 0.05.")
r.figure(f"{P}/gsea_comparison_GO.png", "NES of the top GO terms across time points.", code=["gsea_comparison"])
r.figure(f"{P}/gsea_comparison_KEGG.png", "NES of the top KEGG pathways across time points.", code=["gsea_comparison"])
for k in contrasts:
    r.h3(f"GSEA {k}")
    r.figure(f"{P}/dotplot_GO_{k}.png", f"Top GO terms per ontology and direction, {k}.", code=["dotplot_GO"])
    r.figure(f"{P}/dotplot_KEGG_{k}.png", f"Top KEGG pathways, {k}.", code=["dotplot_KEGG"])
    kk = sig(kegg[k])
    if len(kk):
        top = pd.concat([kk[kk["NES"] > 0].head(8), kk[kk["NES"] < 0].head(8)])
        r.table(top[["ID", "Description", "setSize", "NES", "p.adjust"]], f"Top KEGG pathways per direction, {k}.")
r.figure(f"{P}/gsea_primary.png", f"Running enrichment score of the top KEGG pathways, {primary}.")
pv = sorted(glob.glob(f"{P}/pathview/*.png"))
pv = [f for f in pv if f.endswith(f".{primary}.png")]
if pv:
    r.h3(f"Pathway maps, {primary}")
    r.md("Colours show log2FC. Red = higher after cyclophosphamide, green = lower.")
    names = dict(zip(kegg[primary]["ID"], kegg[primary]["Description"])) if len(kegg[primary]) else {}
    for f in pv:
        pid = os.path.basename(f).split(".")[0]
        r.figure(f, f"KEGG {pid}: {names.get(pid, '')}.", code=None)

# ---------------------------------------------------------------- STRING
r.h2(f"Protein-protein interactions, STRING, {primary}")
linked = len(set(edges["from"]).union(edges["to"])) if len(edges) else 0
r.md(f"""
The {degs[primary]['SYMBOL'].nunique() if len(degs[primary]) else 0} DE genes of `{primary}` were mapped to STRING v{cfg['enrichment']['string_version']}.

* **{len(nodes):,}** proteins were found.
* **{linked:,}** have at least one interaction with score ≥ {cfg['enrichment']['string_score']}. There are **{len(edges):,}** edges.
* Enrichment uses all tested genes as background.
* Tables for Cytoscape: `results/edges_PPI.csv` and `results/nodes_PPI.csv`.
""")
r.figure(f"{P}/rede_PPI.png", "STRING network of the DE genes. Image from the STRING server.", width="85%",
         optional=True)
r.figure(f"{P}/enrichment_STRING.png", "Top STRING terms per category, FDR < 0.05.")
ss = sig(string, "fdr")
if len(ss):
    top_s = ss[ss["category"].isin(["Process", "KEGG", "RCTM", "WikiPathways"])].sort_values("fdr") \
        .groupby("category", sort=False).head(5)
    r.table(top_s[["category", "term", "description", "number_of_genes", "fdr"]], "Top 5 STRING terms per category.")

# ---------------------------------------------------------------- limitations
r.h2("Limitations")
r.md(f"""
* Groups are small, with {groups.min()} to {groups.max()} arrays each. Power is limited.
* The samples are mixed blood leukocytes. A change can reflect cell proportions or expression.
  These data cannot separate the two.
* Contrasts under the unadjusted p rule are exploratory. They have no FDR control.
* Preranked GSEA treats genes as independent. Read its results as descriptive.
""")

# ---------------------------------------------------------------- appendix
r.appendix(
    outputs=[("results/arrays.tsv", "Slides, GEO GSMs, groups and the identical-file check"),
             ("results/probe_filter.tsv", "Probes left after each filter"),
             ("results/geo_value_check.tsv", "Correlation with the authors' normalized values"),
             ("results/normalized_M.csv", "Normalized probe-level M per array, mean of the duplicate spots")]
    + [(f"results/de_{k}.csv", f"limma results, {k} vs {ref}, one row per probe") for k in contrasts]
    + [("results/de_any_time.csv", "F-test across all contrasts, with the log2FC of each"),
       ("results/de_summary.tsv", "DE counts per contrast")]
    + [(f"results/GSEA_GO_{k}.csv / GSEA_KEGG_{k}.csv", f"GSEA tables, {k}") for k in contrasts]
    + [("results/enrichment_STRING.csv", f"STRING enrichment of the DE genes, {primary}"),
       ("results/edges_PPI.csv / nodes_PPI.csv", "PPI network for Cytoscape"),
       ("data/fit.rds", "limma fits, MArrayLM, and design")],
    env_files=sorted(inp.envs),
    config_files=list(inp.config),
    session_file=inp.session,
)
r.write(out.html)
