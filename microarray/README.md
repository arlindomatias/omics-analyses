# Microarray: chemotherapy-induced gene expression changes

Snakemake + R workflows for public GEO microarray datasets on the effects of chemotherapy.

| Project | Description | Report |
|---|---|---|
| [`GSE27422`](GSE27422) | Blood leukocytes of mice, untreated vs 1, 2 and 5 days after cyclophosphamide: two-colour arrays, limma, GSEA, STRING | [Report](https://arlindomatias.github.io/omics-analyses/microarray/GSE27422/reports/report.html) |

Scripts are in [`../scripts/microarray/`](../scripts/microarray). Another array technology needs its own
`01_prepare_<source>.R`, with the same outputs.

Please cite the original authors of the data. Code: [MIT](../LICENSE).
