"""HTML report for the limma proteomics project: input → QC → DE → sensitivity → protein mass → gene sets.

Run through Snakemake (`script:` directive, rule `report`). Project-specific text comes from
`snakemake.params` and cutoffs from the config. It only reads results/, plots/ and reports/sessionInfo.txt;
every number in the text is computed from those tables.
"""
import os
import re
import sys

import pandas as pd

# Shared report module: scripts/html_report.py
sys.path.insert(0, os.path.join(snakemake.scriptdir, ".."))  # noqa: F821
from html_report import Report  # noqa: E402

inp, out, prm, cfg = snakemake.input, snakemake.output, snakemake.params, snakemake.config  # noqa: F821
P = cfg["plots_dir"]
ref, trt = cfg["groups"]["reference"], cfg["groups"]["treatment"]
de_cfg, pre, enr = cfg["de"], cfg["preprocessing"], cfg["enrichment"]
fdr_cut, lfc_cut, set_cut = de_cfg["fdr_cutoff"], de_cfg["logfc_cutoff"], enr["pvalue_cutoff"]

tt = pd.read_csv(inp.top_table)
sens = pd.read_csv(inp.sensitivity)
cam = pd.read_csv(inp.camera)
follow = pd.read_csv(inp.follow)
perm = pd.read_csv(inp.permuted)
summ = pd.read_csv(inp.summary).set_index("key")["value"]
num = lambda key: float(summ[key])  # noqa: E731
text = lambda key: str(summ[key]).replace("; ", ", ")  # noqa: E731

if len(tt) != int(summ["proteins_tested"]):
    sys.exit("The result table and run_summary.csv come from different runs: rerun limma_analysis")

deg = tt[tt["status"] != "NS"]
n_up, n_down = (tt["status"] == "Up").sum(), (tt["status"] == "Down").sum()
main = sens.iloc[0]
alt = sens.iloc[1:]
alt_hits = alt[alt["DE_proteins"] > 0]
real, false = perm[perm["labels"] == "real"].iloc[0], perm[perm["labels"] == "permuted"]
cam_hits = cam[cam["FDR"] < set_cut]
rank = lambda col: int((perm[col] >= real[col]).sum())  # noqa: E731
span = lambda col: " to ".join(str(int(v)) for v in sorted({false[col].min(), false[col].max()}))  # noqa: E731

missing = dict(kv.split("=") for kv in summ["missing_per_sample"].split("; "))
samples = pd.DataFrame({"sample": list(missing), "missing values": [int(v) for v in missing.values()]})
samples["group"] = samples["sample"].str.split("_").str[0]
samples["batch, replicate pair"] = ["B1" if int(s.split("_")[1]) <= 2 else "B2" for s in samples["sample"]]
samples["quantified"] = int(summ["proteins_input"]) - samples["missing values"]
n_ref, n_trt = (samples["group"] == ref).sum(), (samples["group"] == trt).sum()
mde = num("detectable_log2FC")

r = Report(prm.title, subtitle=prm.subtitle, code_files=list(inp.code))
r.kpis([
    (len(samples), "samples"),
    (f"{len(tt):,}", "proteins tested"),
    (f"{len(deg):,}", f"proteins with FDR < {fdr_cut}"),
    (f"{len(cam_hits):,} / {len(cam):,}", f"gene sets with FDR < {set_cut}, camera"),
    (f"{mde:.1f}", "detectable |log2FC|, 80% power"),
])

# ---------------------------------------------------------------- main findings
r.h2("Summary")
de_line = (f"**No protein differs between {trt} and {ref} at FDR < {fdr_cut}.** The smallest FDR is "
           f"{main['min_FDR']:.3f}, for {main['top_protein']}." if not len(deg) else
           f"**{len(deg):,} proteins** pass FDR < {fdr_cut} and |log2FC| > {lfc_cut}: {n_up} up and {n_down} down in {trt}.")
cam_line = (f"**No gene set differs at FDR < {set_cut}**, by camera on {len(cam):,} GO and KEGG sets." if not len(cam_hits) else
            f"**{len(cam_hits):,} of {len(cam):,} gene sets** have FDR < {set_cut}, by camera.")
r.md(f"""
* {de_line}
* {cam_line}
* **This is not evidence of no effect.** With {n_trt} animals per group, the study reliably detects only changes of about
  {mde:.1f} log2 units, or {2 ** mde:.0f}-fold, in a typical protein.
""")

# ---------------------------------------------------------------- design
r.h2("Study design")
r.md(prm.design)
r.md(f"* **{ref}**: {n_ref} samples.\n* **{trt}**: {n_trt} samples.")
r.md(prm.notes)

r.h2("Pipeline")
r.md(prm.pipeline)
r.md(f"""
Shared settings:

* **Filter:** proteins quantified in at least {pre['min_valid_total']} of the {len(samples)} samples.
* **Normalization:** log2, then each sample is centered on a median.
    * The median uses the {int(summ['proteins_complete']):,} proteins quantified in all samples.
    * The median of all detected proteins would depend on depth. A shallow sample misses the weak proteins.
* **Missing values:** the main model uses only observed values. Imputation is only a sensitivity analysis.
* **limma:** `~ group + batch`, `eBayes(trend = TRUE)`. Batch is the replicate pair, 1 and 2 vs 3 and 4.
  Positive log2FC means higher in **{trt}**.
* **DE call:** `FDR < {fdr_cut}` and `|log2FC| > {lfc_cut}`. Unadjusted P values never call a protein.
* **Gene sets:** `limma::camera`, with the correlation within each set estimated from the data.
  GO and KEGG sets have {enr['min_gs_size']} to {enr['max_gs_size']} proteins, among those quantified in all samples.
""")

# ---------------------------------------------------------------- input
r.h2("Input data")
r.md(prm.input_text)
r.md(f"""
* **{int(summ['proteins_input']):,}** protein groups are in the table. **{len(tt):,}** pass the filter.
* {int(summ['proteins_complete']):,} of them have no missing value.
* Replicates 1 and 2 have many more missing values than replicates 3 and 4, in both groups.
* {int(summ['proteins_with_gene']):,} tested proteins map to a gene. The map uses UniProt accession, then symbol, then alias.
""")
r.table(samples[["sample", "group", "batch, replicate pair", "quantified", "missing values"]],
        "Proteins quantified per sample, iBAQ > 0, before the filter.")

# ---------------------------------------------------------------- QC
r.h2("Quality control")
r.h3("Intensity distributions")
r.figure(f"{P}/density_preprocessing.png", "Density of log2 iBAQ per sample, before and after normalization. Color = group, "
         "line type = batch.", width="80%")
r.h3("Sample similarity")
var1, var2 = num("residual_var_B1"), num("residual_var_B2")
r.md(f"""
**The two groups do not form separate clusters on PC1 and PC2.** The B1 samples are much more spread than the B2 samples.

| | B1 | B2 | Ratio |
|---|---|---|---|
| Residual variance | {var1:.2f} | {var2:.2f} | {var1 / var2:.1f} |

* **Before correction:** PC1 holds {summ['pc1_uncorrected_var']}% of the variance.
  The batch explains {summ['pc1_uncorrected_r2_batch']}% of it and the group {summ['pc1_uncorrected_r2_group']}%.
* **After correction:** variance explained is {text('pca_var_explained')}.
  The share of each component explained by the group is {text('pca_group_r2')}.
* The model estimates the batch as a term. The plot removes it with `limma::removeBatchEffect`.
  The group effect is protected. The plot uses the proteins quantified in all samples.
""")
r.figure(f"{P}/pca.png", "PCA after removing the batch. Color = group, shape = batch, or replicate pair.", width="75%")

# ---------------------------------------------------------------- DE
r.h2("Differential abundance")
r.md(f"""
**{len(deg):,} of {len(tt):,} proteins** pass `FDR < {fdr_cut}` and `|log2FC| > {lfc_cut}`.

* {int(main['P_below_0.01'])} proteins have an unadjusted P below 0.01. Chance alone gives about {int(main['expected_by_chance'])}.
* The names in the volcano plot mark the smallest P values. They are not findings.
""")
r.figure(f"{P}/volcano.png", f"Volcano plot: log2 fold change vs unadjusted P. Red = up in {trt}, blue = down, gray = not "
         "significant by FDR.", width="80%")
r.figure(f"{P}/md_plot.png", "Mean log2 intensity vs log2 fold change. The spread is larger for weak proteins.", width="70%")
if len(deg) >= 2:
    r.figure(f"{P}/heatmap_DE.png", "Called proteins: log2 intensities after removing the batch, scaled per row. The "
             "separation of the groups follows from the selection of the proteins.", width="70%")

r.h3("P-value diagnostics")
low = int((tt["P.Value"] < 0.02).sum())
r.md(f"""
**{'There is no peak near zero' if low <= len(tt) * 0.02 * 1.2 else 'There is an excess of small P values'}.** The first bar, P < 0.02, holds {low} proteins. {len(tt) * 0.02:.0f} are expected.

* If many proteins changed, the histogram would peak near zero, above the dashed line.
* The dashed line is the flat expectation.
* In the QQ plot, points on the line behave as expected with no effect.
""")
r.figure(f"{P}/pvalue_diagnostics.png", "Left: unadjusted P values. Dashed line = flat expectation. Right: QQ plot of the "
         "moderated t statistics.", width="90%")
r.figure(f"{P}/sa_plot.png", "Variance trend used by `eBayes(trend = TRUE)`: weak proteins vary more.", width="60%")

r.h3("Proteins with the smallest P values")
cols = ["label", "protein_name", "logFC", "AveExpr", "P.Value", "adj.P.Val", f"n_missing_{ref}", f"n_missing_{trt}",
        "mass_kDa", "MI_P.Value"]
r.table(tt.head(15)[cols].assign(protein_name=lambda d: d["protein_name"].astype(str).str.slice(0, 50)),
        f"The 15 smallest P values, for reference. {len(deg)} of them are called. `n_missing_*` = samples without a value. "
        "`MI_P.Value` = P with multiple imputation." if len(deg) < 15 else "The 15 smallest P values.")
r.md(f"The full table is `results/{trt}_vs_{ref}_limma_all.csv`.")

# ---------------------------------------------------------------- sensitivity
r.h2("Does the conclusion depend on the method?")
if len(alt_hits):
    same = alt_hits["top_protein"].nunique() == 1 and (alt_hits["DE_proteins"] == 1).all()
    hits_txt = (f"In {len(alt_hits)} of the {len(alt)} alternatives "
                + (f"one protein, **{alt_hits['top_protein'].iloc[0]}**, passes the cutoff" if same else
                   f"{alt_hits['DE_proteins'].min()} to {alt_hits['DE_proteins'].max()} proteins pass the cutoff")
                + ". Smallest FDR: " + "; ".join(f"{s}, {f:.3f}" for s, f in zip(alt_hits["specification"], alt_hits["min_FDR"])) + ".")
else:
    hits_txt = "No protein passes the cutoff in any of them."
n_false_hit = int((false["DE_proteins"] > 0).sum())
r.md(f"""
{hits_txt}

* **A single protein near the cutoff is not evidence of a treatment effect.** Permuted labels also give at least one
  such protein in the main model, in {n_false_hit} of {len(false)} splits.
* The main model was not fixed in a protocol before the data were seen. It was chosen for its assumptions.
  It has no imputed values, and its reference does not depend on depth.
* The table therefore repeats the test with other reasonable choices.
""")
r.table(sens.rename(columns={"P_below_0.01": "P < 0.01", "expected_by_chance": "expected by chance", "min_FDR": "smallest FDR",
                             "top_protein": "top protein", "DE_proteins": "called", "r_logFC_with_main": "r of log2FC with main"}),
        "The same comparison with other choices.")
r.md(f"""
**Missing values.** For these proteins, the fold change depends strongly on the assumption about missing values.

* {int(summ['n_with_missing']):,} tested proteins have one or two missing values.
* They were imputed {pre['n_imputations']} times from the low end of each sample.
  The distribution is N(mean - {pre['impute_shift']} SD, {pre['impute_width']} SD).
* Rubin's rules pool the fits. Imputed and observed fold changes correlate at r = {num('r_MI_with_missing'):.2f}.
""")
r.figure(f"{P}/sensitivity_imputation.png", "Proteins with missing values: log2FC from observed values vs multiple imputation.",
         width="60%")

# ---------------------------------------------------------------- mass
r.h2("Protein mass")
r.md(f"""
**Fold changes follow protein mass. This cannot be assigned to the treatment.**
Do not read sets of small proteins as biology here.

* Small proteins tend to have higher values in {trt}. Spearman of log2FC with mass is **{num('rho_mass'):.2f}**.
* Two animals of the **same** group and batch show the same kind of trend: {text('rho_mass_within_groups')}.
* {int((perm['rho_mass'].abs() >= abs(real['rho_mass'])).sum())} of the {len(perm)} ways to label the samples give a trend at least as strong. This count includes the real one.
* Uneven recovery between gel lanes is a plausible cause. It was not tested.

**This matters for pathways.** Proteins of the respiratory chain and the ribosome are small, so they follow this trend.
The gene set test below is therefore also shown after removing the mass trend of each sample.
""")
r.figure(f"{P}/mass_trend.png", "A: log2FC vs protein mass. Black line = local trend. B: for each sample, the trend of its "
         "deviation from the protein mean. Samples of one group do not share a common curve.")

# ---------------------------------------------------------------- gene sets
r.h2("Gene sets")
r.md(f"""
**{len(cam_hits):,}** of the tested sets have FDR < {set_cut}.

| | Smallest FDR |
|---|---|
| camera | {cam['FDR'].min():.2f} |
| camera, after removing the mass trend | {cam['FDR_mass_adjusted'].min():.2f} |

* {int(summ['n_sets_GO']):,} GO sets and {0 if pd.isna(summ['n_sets_KEGG']) else int(summ['n_sets_KEGG']):,} KEGG sets were tested.
* `camera` asks whether the proteins of a set change more than the other proteins.
  It takes into account that proteins of a set vary together.
""")
r.table(cam.head(10)[["ID", "Description", "proteins", "direction", "mean_log2FC", "median_mass_kDa", "P.Value", "FDR",
                      "FDR_mass_adjusted"]],
        f"The 10 gene sets with the smallest P values, for reference. {len(cam_hits)} sets are significant. The full table is "
        "`results/gene_sets_camera.csv`.")

r.h3("The same analysis with permuted labels")
r.md(f"""
| Result | Real labels | Permuted labels |
|---|---|---|
| Proteins with P < 0.01 | {int(real['P_below_0.01'])} | {span('P_below_0.01')} |
| Preranked GSEA, GO terms | {int(real['GSEA_GO_terms'])} | {span('GSEA_GO_terms')} |
| camera, GO sets | {int(real['camera_GO_sets'])} | {span('camera_GO_sets')} |

* **Splits:** all {len(perm)} ways to split the samples into two balanced groups, with half of each group in every batch.
  {len(false)} of them do not correspond to the treatment.
* **GSEA is not used for conclusions here.** Its terms are not reported.
    * The real labels rank {rank('GSEA_GO_terms')} of {len(perm)}.
    * GSEA treats proteins as independent. Any trend shared by many proteins becomes a list of terms.
* **camera** gives no false lists. With n = {n_trt} it also has little power.
* This shows the level of noise. It is not an exact test.
  The permuted splits share samples, and some keep part of the real grouping.
""")
r.figure(f"{P}/permuted_labels.png", "Number of results. Red: real labels. Gray: permuted labels.", width="75%")

r.h3("Hypothesis: chromatin and DNA-binding proteins")
neg = int((follow["difference_log2"] < 0).sum())
excl = int(((follow["CI_low"] > 0) | (follow["CI_high"] < 0)).sum())
r.md(f"""
**This is a hypothesis for later studies, not a result.** It has no support at the FDR level.

* {neg} of {len(follow)} chromatin and DNA-binding sets have a lower score in {trt}, after removing the mass trend.
* The 95% confidence interval excludes zero in {excl}.
* The sets were chosen after seeing the data. They share many proteins.
* None of them passes camera. The smallest FDR is {follow['FDR_camera'].min():.2f}.
* The samples are the supernatant of a RIPA extraction, which recovers chromatin incompletely.
  A difference in extraction would look the same.
""")
r.figure(f"{P}/follow_up_sets.png", "Score of each set per animal: mean of the set minus mean of the other proteins. The mass trend "
         "is removed.")
r.table(follow.rename(columns={"difference_log2": f"{trt} - {ref}, log2", "P_score": "P, score", "FDR_camera": "FDR, camera",
                               "FDR_camera_mass_adjusted": "FDR, camera, mass removed"}),
        "Difference of the set scores, with 95% confidence interval. The model includes batch. P is not adjusted.")

# ---------------------------------------------------------------- limitations
r.h2("Limitations")
r.md(f"""
* **There are few animals.** With n = {n_trt} per group, 80% power needs changes of about {mde:.1f} log2 units.
    * This is for a protein of median variability, at FDR 5% if 100 proteins change.
    * A two-fold change would need about {int(num('n_per_group_for_log2FC_1'))} animals per group.
    * Smaller changes may exist.
* **The two batches are unequal.** B1 is noisier than B2. Their fold changes hardly agree, with
  r = {num('r_logFC_batches'):.2f}.
* **The acquisition order was fixed.** {ref} always ran before {trt} inside a block, per the raw-file times in PXD017271.
  Instrument drift inside a block cannot be separated from the treatment.
* **Values follow protein mass.** The cause is not known. Removing the trend can also remove a real change of small proteins.
* **iBAQ** estimates the amount of each protein within a sample.
  It is less suited than LFQ intensities to compare samples.
* **The tissue is whole hippocampus.** A change in cell composition cannot be separated from a change inside cells.
""")


# ---------------------------------------------------------------- appendix
def annotation_snapshots():
    """Version and date of the annotation used by the gene set tests."""
    with open(inp.session, encoding="utf-8") as fh:
        version = re.search(r"org\.Mm\.eg\.db_([0-9.]+)", fh.read())
    rows = [("org.Mm.eg.db", f"version {version.group(1)}" if version else "not recorded",
             "GO terms and ID mapping, conda pin")]
    if inp.kegg_release:
        rel = pd.read_csv(inp.kegg_release[0], sep="\t").iloc[0]
        rows.append(("KEGG gene-pathway tables", f"last KEGG update {rel['kegg_last_update']}; downloaded {rel['downloaded']}",
                     "KEGG REST; checksums in `data/kegg_release.tsv`"))
    return pd.DataFrame(rows, columns=["resource", "version / date", "notes"])


r.appendix(
    outputs=[
        ("data/processed.csv", "Annotation and raw iBAQ of the Sham and ACT samples, from Table S1"),
        (f"results/{trt}_vs_{ref}_limma_all.csv", "limma results for every tested protein, with the multiple-imputation columns"),
        (f"results/{trt}_vs_{ref}_limma_DE.csv", "Proteins that pass the cutoffs. The table may be empty"),
        ("results/sensitivity_models.csv", "The comparison with other methodological choices"),
        ("results/gene_sets_camera.csv", "camera, GO and KEGG, before and after removing the mass trend"),
        ("results/follow_up_sets.csv", "Scores of the chromatin and DNA-binding sets"),
        ("results/permuted_labels.csv", "Results with the real and the permuted labels"),
        ("results/run_summary.csv", "Key numbers of the run, read by this report"),
    ],
    env_files=sorted(inp.envs),
    config_files=list(inp.config),
    session_file=inp.session,
    snapshots=annotation_snapshots(),
)

r.write(out.html)
