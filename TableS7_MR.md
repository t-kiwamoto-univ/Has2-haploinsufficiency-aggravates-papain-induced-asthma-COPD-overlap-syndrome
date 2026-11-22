# HAS2 Mendelian randomization across 23 outcomes

`TableS7_MR.r` is the historical filename for the 23-outcome component of supplementary Table S9 in the revised manuscript. Table S7 in the revised manuscript contains HPA cell-type expression data.

## Inputs and execution

Run from the repository root with R, TwoSampleMR, dplyr, tidyr and readr. Supply the original GTEx Portal exposure export at `data/HAS2_eQTL_GTEx_Portal.csv`. Its required columns are `Variant Id`, `SNP Id`, `Tissue`, `NES` and `P-Value`.

Set the environment variable `OPENGWAS_JWT` locally before running. For example, set it in your user-level R environment file, restart R, and check availability using `nzchar(Sys.getenv("OPENGWAS_JWT"))`. This check prints only TRUE or FALSE. The script reads the environment at startup and stops if the token is missing or a placeholder.

```sh
Rscript TableS7_MR.r
```

The 23 queried GWAS IDs are listed in the script. `ukb-b-19657` is FEV1. The separate FEV1/FVC analysis uses `ebi-a-GCST007431`. See the [Table 2 instructions](table2/README.md), [Figure 6D–E instructions](figure6de/README.md) and [23-outcome script](TableS7_MR.r).

## Instrument strength and output

The screen applies linkage disequilibrium clumping and harmonises the retained variants with each outcome. For each single-SNP MR estimate, the script identifies the retained SNP by exposure and outcome ID and retrieves its R² and F statistic by tissue and SNP. Exact duplicate strength records are collapsed. Conflicting strengths, unresolved single-SNP mappings and joins that change the number of estimates stop the export. Multi-SNP estimates retain their MR results and have missing values for the individual SNP, R² and F columns.

The new run writes `data/HAS2_All_Outcomes_with_F_stat.csv`. It preserves the original MR columns and adds `id.exposure`, `id.outcome` and `SNP` for traceability. The `b` and `se` columns use the source GWAS scale. The `or*` columns are exponentiated values and represent odds ratios only for source coefficients on the log-odds scale. The outcome loop can skip unavailable results or failed requests. Check the returned outcome IDs against the 23 requested IDs before comparing a run with the submission.

The [archived MR results](figure6de/HAS2_All_Outcomes_with_F_stat_final.csv) give the published analysis output across the full set of outcomes. The archived entries for these 23 IDs have one Wald-ratio estimate for each of two tissues per ID. The archived results do not record the retained SNP on each row.
