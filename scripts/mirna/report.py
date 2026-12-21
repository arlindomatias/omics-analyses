"""HTML report of a miRNA-seq project: design → input/QC → edgeR models → paper candidates → target enrichment.

Run through Snakemake (`script:` directive, rule `report`). Dataset-specific prose comes from
`snakemake.params`; every number is computed from results/ (never hard-coded). Reads only plots/ and results/.
"""
import os
import sys

import pandas as pd

# Shared report module: <repository>/scripts/html_report.py (this script lives in scripts/mirna/).
sys.path.insert(0, os.path.join(snakemake.scriptdir, ".."))  # noqa: F821
from html_report import Report  # noqa: E402

inp, out, prm = snakemake.input, snakemake.output, snakemake.params  # noqa: F821
cfg = snakemake.config  # noqa: F821
P = "plots"
ref, trt = cfg["groups"]["reference"], cfg["groups"]["treatment"]
desc = cfg["groups"].get("descriptions", {})
padj_cut, lfc_cut = float(cfg["de"]["padj"]), float(cfg["de"]["lfc"])
fallback_cut = float(cfg["de"].get("pvalue_fallback", 0.01))
models = cfg["models"]
primary = cfg["primary_model"]
candidates = list(cfg.get("candidates", []))
ecfg = cfg["enrichment"]


def read(path, sep=","):
    try:
        return pd.read_csv(path, sep=sep)
    except (pd.errors.EmptyDataError, FileNotFoundError):
        return pd.DataFrame()


def short(m):
    return m.replace("hsa-", "")


def hits(tt):
    """Same rule as deg_criterion()/de_hits() in 00_common.R."""
    mode = cfg["de"].get("criterion", "auto")
    fb = mode == "pvalue" or (mode == "auto" and not bool((tt["padj"] < padj_cut).any()))
    col, cut = ("pvalue", fallback_cut) if fb else ("padj", padj_cut)
    return tt[(tt[col] < cut) & (tt["log2FoldChange"].abs() > lfc_cut)], col, cut, fb


coldata = read(inp.coldata)
geo_check = read(inp.geo_check, "\t")
lib = read(inp.library_qc, "\t")
summary = read(inp.summary, "\t")
tables = {m: read(f"results/de_{m}.csv") for m in models}
cand = read(inp.candidates, "\t")
targets = read(inp.targets, "\t")
de_targets = read(inp.de_targets)
go = read(inp.go)
kegg = read(inp.kegg)

n_pat = coldata["patient"].nunique()
tested = len(tables[primary])
prim_hits, prim_col, prim_cut, prim_fb = hits(tables[primary])

r = Report(prm.title, subtitle=prm.subtitle, code_files=list(inp.code))
r.kpis([
    (f"{n_pat} × 2", "patients × draws"),
    (f"{len(coldata)}", "libraries"),
    (f"{tested:,}", "miRNAs tested"),
    (f"{int((prim_hits['log2FoldChange'] > 0).sum())} / {int((prim_hits['log2FoldChange'] < 0).sum())}",
     f"up / down, {primary} model" + (f", p < {prim_cut:g}" if prim_fb else "")),
    (f"{int((tables[primary]['padj'] < padj_cut).sum())}", f"miRNAs at FDR < {padj_cut:g}, {primary}"),
])

# ---------------------------------------------------------------- summary
r.h2("Summary")
r.md(f"""
* **{int((tables[primary]['padj'] < padj_cut).sum())} of {tested:,} miRNAs** reach FDR < {padj_cut:g} in the {primary} model.
* {len(prim_hits)} miRNAs pass {"the exploratory rule, unadjusted p" if prim_fb else "FDR"} < {prim_cut:g} and |log2FC| > {lfc_cut:g}.
* There is no untreated control group. Changes cannot be attributed to oxaliplatin or neuropathy.
""")

# ---------------------------------------------------------------- design
r.h2("Study design")
r.md(prm.design)
r.md(f"**Source:** {prm.paper}")
r.md(f"* **{ref}**: {desc.get(ref, '')}, {int((coldata['timepoint'] == ref).sum())} samples.\n"
     f"* **{trt}**: {desc.get(trt, '')}, {int((coldata['timepoint'] == trt).sum())} samples.")

per_patient = (coldata.pivot(index="patient", columns="timepoint",
                             values=["folfox_cycles", "ctcae_grade", "oxaliplatin_total_mg"]))
per_patient.columns = [f"{v}_{t}" for v, t in per_patient.columns]
pp = coldata.drop_duplicates("patient").set_index("patient")[["age", "sex", "tnm_stage", "delta_grade"]]
pp = pp.join(per_patient[[f"folfox_cycles_{ref}", f"folfox_cycles_{trt}", f"ctcae_grade_{ref}",
                          f"ctcae_grade_{trt}", f"oxaliplatin_total_mg_{ref}", f"oxaliplatin_total_mg_{trt}"]])
r.table(pp.reset_index(), "Patients, curated from Table 1 of the paper. Columns: FOLFOX cycles, "
        "NCI-CTCAE CIPN grade and cumulative oxaliplatin dose in mg at each draw. `delta_grade` = late - early. "
        "Source: `data/samples.tsv`.",
        digits=0)
dg = pp["delta_grade"].value_counts().sort_index()
r.md("CIPN grade change between the draws: " + ", ".join(f"**{int(k):+d}** in {v} patients" for k, v in dg.items())
     + ". Cycles, cumulative dose and grade all rise between the draws. They cannot be separated.")

r.h3("GEO metadata")
bad = geo_check[~(geo_check["cycles_match"] & geo_check["grade_match"])]
r.md(f"""
GEO does not match the paper for **{len(bad)} of {len(geo_check)} samples**.

* Cycles differ in {int((~geo_check['cycles_match']).sum())} samples. Grade differs in {int((~geo_check['grade_match']).sum())}.
* GEO lists the late draws almost uniformly as "7 cycles & grade 2".
* This analysis uses Table 1 of the paper, in `data/samples.tsv`.
* The comparison is in `results/geo_metadata_check.tsv`.
""")
if len(bad):
    r.table(bad[["sample_id", "gsm", "paper_cycles", "geo_cycles", "paper_grade", "geo_grade"]],
            "Samples whose GEO characteristics differ from the paper.", digits=0)

r.h3("What the authors did")
r.md(prm.paper_analysis)

# ---------------------------------------------------------------- pipeline
if cfg["de"].get("criterion", "auto") == "pvalue":
    de_rule_text = (f"DE miRNAs: **unadjusted `p < {fallback_cut:g}`** and `|log2FC| > {lfc_cut:g}` in every model. "
                    f"No miRNA reaches FDR < {padj_cut:g} in the primary model. The lists are **exploratory**. "
                    "Every table reports the FDR.")
else:
    de_rule_text = (f"DE miRNAs: `FDR < {padj_cut:g}` and `|log2FC| > {lfc_cut:g}`. If no miRNA reaches FDR < "
                    f"{padj_cut:g}, the unadjusted `p < {fallback_cut:g}` is used and the list is flagged as "
                    "**exploratory**.")
r.h2("Pipeline")
r.md(f"""
1. **prepare**, `01_prepare_geo.R`: reads the {len(coldata)} GEO count files, raw reads per mature miRNA.
   It joins the curated sample sheet and checks it against GEO.
2. **differential**, `02_differential_expression.R`: filters, normalizes, plots QC and fits the models.
    * Filter: ≥ {cfg['filter']['min_count']} reads in ≥ {cfg['filter']['min_samples']} samples.
    * Normalization: TMM.
    * Test: one edgeR quasi-likelihood fit per model, with `glmQLFit(robust = TRUE)` and `glmQLFTest`.
3. **targets**, `03_targets.R`: validated targets of every tested miRNA, from multiMiR.
    * Databases: {', '.join(cfg['targets']['databases'])}.
    * miRTarBase limited to strong evidence: {cfg['targets'].get('mirtarbase_strong_only')}.
4. **kegg_annotation**: KEGG `{ecfg['organism_kegg']}` gene-pathway table, downloaded once.
5. **enrichment**, `04_target_enrichment.R`: GO BP and KEGG over-representation.
   It tests the targets of the DE miRNAs of the **{primary}** model.
   The background is the targets of all tested miRNAs.
6. **report**: this page.

{de_rule_text} Positive log2FC = higher in the **{trt}** draw.
""")

# ---------------------------------------------------------------- QC
r.h2("Input data and quality control")
r.md(f"""
After filtering, **{tested} miRNAs** are tested.

| Per library | Value |
|---|---|
| Reads mapped to miRBase | {lib['reads'].min() / 1e6:.1f} to {lib['reads'].max() / 1e6:.1f} M |
| miRNAs with at least one read, of {int(lib['mirnas_annotated'].iloc[0]):,} annotated | {lib['detected'].min()} to {lib['detected'].max()} |
| miRNAs with ≥ 10 reads | {lib['detected_10'].min()} to {lib['detected_10'].max()} |
| Share of the ten most abundant miRNAs | {100 * lib['top10_share'].min():.0f} to {100 * lib['top10_share'].max():.0f}% |
| Most abundant miRNA | {', '.join(sorted(set(lib['top_mirna'].map(short))))} |
""")
r.table(lib, "Reads, detected miRNAs and dominance of the top miRNAs per library. Source: `results/library_qc.tsv`.",
        digits=3, collapsed=True)
r.figure(f"{P}/library_sizes.png", "Reads and detected miRNAs per library.")
r.figure(f"{P}/top_mirnas.png", "Share of reads taken by the 10 most abundant miRNAs.")
r.h3("Hemolysis")
num, den = cfg["qc"]["hemolysis_numerator"], cfg["qc"]["hemolysis_denominator"]
r.md(f"""
Red blood cells release {short(num)} into plasma. The ratio {short(num)} / {short(den)} is a common hemolysis indicator.

* In qPCR, ΔCq > 7 marks hemolysis. It is about a 128-fold ratio, log2 = 7.
* Sequencing ratios are not on the same scale.
* Use the plot to spot samples that stand out, and pairs whose draws differ.
""")
r.figure(f"{P}/hemolysis.png", f"log2 ratio of CPM {short(num)} / {short(den)} per draw, pseudocount 1. "
         "Crosses mark samples with no read of the denominator.", width="70%")
r.h3("Sample similarity")
r.figure(f"{P}/density_logcpm.png", "Distribution of log2 CPM of the tested miRNAs, after TMM.", width="80%")
r.figure(f"{P}/mds.png", "MDS of log2 CPM. Lines join the two draws of the same patient.", width="80%")
r.figure(f"{P}/sample_correlation.png", "Pearson correlation of log2 CPM centred per miRNA.", width="85%")

# ---------------------------------------------------------------- models
r.h2("Differential expression")
r.md("Every model is fitted on the same filtered, TMM-normalized counts.")
show = summary[["model", "formula", "coef", "mirnas_tested", "common_bcv", "prior_df", "padj_only",
                "min_padj", "de_criterion", "de_up", "de_down", "p_below_fallback", "expected_by_chance"]]
r.table(show, f"Models. `padj_only` = miRNAs at FDR < {padj_cut:g}. "
        f"`p_below_fallback` = miRNAs at p < {fallback_cut:g}. `expected_by_chance` = the same under the null. "
        "Source: `results/de_summary.tsv`.",
        digits=3)
r.h3("Model fit")
r.figure(f"{P}/bcv.png", f"Biological coefficient of variation, {primary} model.", width="70%")
r.figure(f"{P}/ql_dispersion.png", f"Quasi-likelihood dispersions, {primary} model.", width="70%")

for m, spec in models.items():
    tt = tables[m]
    h, col, cut, fb = hits(tt)
    s = summary[summary["model"] == m].iloc[0]
    r.h3(f"Model: {m}")
    r.md(f"`{spec['formula']}`, coefficient `{spec['coef']}`. {spec.get('description', '')}")
    if fb:
        r.md(f"""
> **{int(s['padj_only']) if s['padj_only'] else 'No'} miRNA{'' if s['padj_only'] == 1 else 's'} reach{'es' if s['padj_only'] == 1 else ''} FDR < {padj_cut:g}.** Treat the list as exploratory.
>
> * The smallest FDR is {s['min_padj']:.3g}. The DE list uses the unadjusted p-value.
> * {int(s['p_below_fallback'])} miRNAs have p < {cut:g}. Chance alone gives {s['expected_by_chance']:g}.
> * **{len(h)}** remain with the fold-change cutoff: {int((h['log2FoldChange'] > 0).sum())} up and {int((h['log2FoldChange'] < 0).sum())} down.
""")
    else:
        r.md(f"**{len(h)} miRNAs** pass FDR < {padj_cut:g} and |log2FC| > {lfc_cut:g}: "
             f"{int((h['log2FoldChange'] > 0).sum())} up and {int((h['log2FoldChange'] < 0).sum())} down.")
    r.figure(f"{P}/volcano_{m}.png", f"Volcano plot, {m} model. Labels: top 10 and the candidates of the paper.",
             code=["volcano"])
    r.figure(f"{P}/pvalue_histogram_{m}.png", f"P-value histogram, {m} model. Flat means "
             "no detectable signal. A peak near 0 means some miRNAs change.", width="60%",
             code=["pvalue_histogram"])
    cols = ["mirna", "logCPM", "log2FoldChange", "pvalue", "padj", f"mean_cpm_{ref}", f"mean_cpm_{trt}", "detected"]
    r.table(tt[cols].head(10), f"Top 10 miRNAs by p-value, {m} model. Source: `results/de_{m}.csv`.", digits=3)

r.h3("Top miRNAs within patients")
r.figure(f"{P}/heatmap.png", f"Top {min(tested, cfg['plots'].get('heatmap_max_mirnas', 40))} miRNAs of the "
         f"{primary} model. Values: log2 CPM centred within each patient, so the two draws sum to zero. "
         "Colours show the within-patient change.")
r.h3("Paired vs unpaired")
r.md(f"""
The {primary} model removes the between-patient differences from the residual variance.

* Where it gains power, miRNAs lie above the diagonal on the x-axis side.
* Where the patient effect is weak, the two models agree.
""")
r.figure(f"{P}/model_comparison.png", f"-log10 p of each miRNA in the {primary} model vs the other models. "
         "Red: candidates of the paper.")

# ---------------------------------------------------------------- candidates
r.h2("Candidate miRNAs of the paper")
lines = []
for _, c in cand.iterrows():
    nm = short(c["mirna"])
    if not c["in_data"]:
        lines.append(f"* **{nm}** is not in the count table.")
        continue
    base = (f"* **{nm}**: {int(c['reads_total']):,} reads in total.\n"
            f"    * Detected in {int(c['detected'])} of {len(coldata)} libraries. "
            f"{int(c['samples_ge_min_count'])} have ≥ {cfg['filter']['min_count']} reads.\n"
            f"    * Higher in the {trt} draw in {int(c['patients_up'])} of {n_pat} patients. "
            f"The median paired change is {c['median_paired_log2_change']:+.2f} log2 CPM.\n"
            f"    * Paired Wilcoxon p = {c['paired_wilcoxon_p']:.3g}.\n")
    if c["tested"]:
        base += "\n".join(
            f"    * edgeR, {m}: log2FC {c[f'{m}_log2FC']:+.2f}, p = {c[f'{m}_pvalue']:.3g}, FDR = {c[f'{m}_padj']:.3g}."
            for m in models)
    else:
        base += "    * Filtered out before edgeR, because it has too few reads."
    lines.append(base)
r.md("\n".join(lines))
r.figure(f"{P}/candidates.png", "Candidate miRNAs per patient at both draws, log2(CPM + 1) before filtering.")
r.table(cand, "Candidate miRNAs in every model. Source: `results/candidates.tsv`.", digits=3, collapsed=True)

# ---------------------------------------------------------------- targets
r.h2("Validated targets and enrichment")
n_univ = targets["target_entrez"].nunique() if len(targets) else 0
n_mir_t = targets["mirna"].nunique() if len(targets) else 0
r.md(f"""
* {n_mir_t} of the {tested} tested miRNAs have validated targets in multiMiR.
* They cover **{n_univ:,} genes**, the enrichment universe.
* The **{primary}** model has {len(prim_hits)} DE miRNAs {"at the exploratory p < " + format(prim_cut, "g") if prim_fb else "at FDR < " + format(prim_cut, "g")}.
* They have {de_targets['target_entrez'].nunique() if len(de_targets) else 0:,} validated targets.
  By direction: {", ".join(f"{d} {g['target_entrez'].nunique():,}" for d, g in de_targets.groupby('direction')) if len(de_targets) else "none"}.

The background is the targets of all tested miRNAs. The test therefore compares targets of changed miRNAs
with targets of plasma miRNAs in general.

**Two caveats:**

* Validated-target databases are biased towards well-studied miRNAs and genes.
* A target list does not show that the miRNA acts in the relevant tissue. Here that is peripheral nerve.
""")
if len(de_targets):
    per_mir = (de_targets.groupby(["mirna", "direction"])["target_entrez"].nunique()
               .rename("validated_targets").reset_index().sort_values("validated_targets", ascending=False))
    top = per_mir.iloc[0]
    total = de_targets["target_entrez"].nunique()
    r.table(per_mir, "Validated targets per DE miRNA.", digits=0)
    r.md(f"{short(top['mirna'])} alone contributes {int(top['validated_targets'])} of the {total} target genes, "
         f"or {100 * top['validated_targets'] / total:.0f}%. The enrichment mostly describes its known biology.")
for name, d in (("GO BP", go), ("KEGG", kegg)):
    if len(d):
        sig = d[d["p.adjust"] < float(ecfg["pvalue_cutoff"])]
        r.md(f"**{name}:** {len(sig)} terms at adjusted p < {ecfg['pvalue_cutoff']}"
             + (f". By direction: {', '.join(f'{k} {v}' for k, v in sig['direction'].value_counts().items())}." if len(sig) else "."))
        r.table(d.sort_values("p.adjust")[["direction", "ID", "Description", "GeneRatio", "BgRatio", "pvalue",
                                           "p.adjust", "Count"]].head(15),
                f"Top {name} terms. Source: `results/target_enrichment_{'GO' if name == 'GO BP' else 'KEGG'}.csv`.", digits=3)
    else:
        r.md(f"**{name}:** no result. No DE miRNA has validated targets, or no term was tested.")
r.figure(f"{P}/target_enrichment.png", "Top GO BP and KEGG terms per direction of the DE miRNAs.")

# ---------------------------------------------------------------- interpretation
r.h2("Interpretation and limitations")
cand_txt = []
for _, c in cand.iterrows():
    if c["in_data"] and c["tested"]:
        cand_txt.append(f"    * {short(c['mirna'])}: paired p = {c[f'{primary}_pvalue']:.3g}, "
                        f"FDR = {c[f'{primary}_padj']:.3g}.")
    elif c["in_data"]:
        cand_txt.append(f"    * {short(c['mirna'])}: filtered out. Only {int(c['samples_ge_min_count'])} samples "
                        f"have ≥ {cfg['filter']['min_count']} reads.")
r.md(f"""
* **There is no control group.** Every change is relative to the earlier draw of the same patient.
    * It reflects cumulative FOLFOX exposure.
    * It also reflects time, disease course, surgery recovery and supportive medication.
    * It cannot be attributed to oxaliplatin or to neuropathy specifically.
* **The data are small and sparse.** {n_pat} patients have {tested} miRNAs with enough reads.
  The {primary} model finds {int((tables[primary]['padj'] < padj_cut).sum())} miRNAs at FDR < {padj_cut:g}.
* **Candidates of the paper.** {"Results of the " + primary + " model:" if cand_txt else "They were not tested."}
{chr(10).join(cand_txt)}
    * The authors used unadjusted p < 0.05 and unpaired groups. With ~2,600 miRNAs, chance gives some hits.
* **CIPN.** The `cipn_worsening` model asks whether the change is larger when the grade rose more.
  Δgrade is 0, +1 or +2 in only {n_pat} patients. The model can only flag large effects.
""")

# ---------------------------------------------------------------- appendix
outputs = [
    ("data/samples.tsv", "Curated sample sheet, from Table 1 of the paper"),
    ("data/counts.csv", "Raw counts, all miRNAs × samples"),
    ("data/colData.csv", "Sample metadata used in the models"),
    ("results/geo_metadata_check.tsv", "GEO characteristics vs the paper"),
    ("results/library_qc.tsv", "Reads and detection per library"),
    ("results/log2_cpm.csv", "log2 CPM of the tested miRNAs, after TMM"),
    ("results/de_summary.tsv", "One row per model"),
] + [(f"results/de_{m}.csv", f"edgeR QL results, {m} model") for m in models] + [
    ("results/candidates.tsv", "Candidate miRNAs of the paper in every model"),
    ("results/de_mirna_targets.csv", f"Validated targets of the DE miRNAs, {primary}"),
    ("results/target_enrichment_GO.csv", "GO BP over-representation of the targets"),
    ("results/target_enrichment_KEGG.csv", "KEGG over-representation of the targets"),
]
r.appendix(outputs, env_files=list(inp.envs), config_files=list(inp.config), session_file=inp.session)
r.write(out.html)
