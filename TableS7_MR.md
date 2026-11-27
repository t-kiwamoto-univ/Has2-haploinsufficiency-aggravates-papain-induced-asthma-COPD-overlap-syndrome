# HAS2 Mendelian randomization across 23 outcomes

`TableS7_MR.r` is the historical filename for the 23-outcome component of supplementary Table S9 in the revised manuscript. Table S7 in the revised manuscript contains HPA cell-type expression data.

## Inputs and execution

Run from the repository root with R, TwoSampleMR, ieugwasr (1.1.0+), dplyr, tidyr, readr, httr, jsonlite and Python 3.8+ (standard library). Keep `mr23_run.py` and `mr_association_probe.R` beside `TableS7_MR.r`. The R entry point finds Python on PATH, or accepts the interpreter path in `MR23_PYTHON`. The original GTEx Portal exposure export is included at `data/HAS2_eQTL_GTEx_Portal.csv`. Its required columns are `Variant Id`, `SNP Id`, `Tissue`, `NES` and `P-Value`.

Set the environment variable `OPENGWAS_JWT` locally before running. For example, set it in your user-level R environment file, restart R, and check availability using `nzchar(Sys.getenv("OPENGWAS_JWT"))`. This check prints only TRUE or FALSE. The clumping and outcome-fetch steps read this environment variable. Keep the same R/Python environment when resuming.

```sh
Rscript TableS7_MR.r
```

The 23 queried GWAS IDs are listed in the script. `ukb-b-19657` is FEV1. The separate FEV1/FVC analysis uses `ebi-a-GCST007431`. See the [Table 2 instructions](table2/README.md), [Figure 6D–E instructions](figure6de/README.md) and [23-outcome script](TableS7_MR.r).

## Instrument strength and output

The screen applies linkage disequilibrium clumping and harmonises the retained variants with each outcome. For each single-SNP MR estimate, the script identifies the retained SNP by exposure and outcome ID and retrieves its R² and F statistic by tissue and SNP. Exact duplicate strength records are collapsed. Conflicting strengths, unresolved single-SNP mappings and joins that change the number of estimates stop the export. Multi-SNP estimates retain their MR results and have missing values for the individual SNP, R² and F columns.

The MR export preserves the original MR columns and adds `id.exposure`, `id.outcome` and `SNP` for traceability. The `b` and `se` columns use the source GWAS scale. The `or*` columns are exponentiated values and represent odds ratios only for source coefficients on the log-odds scale. 

## Status and retry

Run the same command to start or resume. A new run saves the clumped exposure and the list of 23 requested GWAS IDs before querying outcomes. Each study is fetched with `TwoSampleMR::extract_outcome_data()` using the original direct/proxy settings. For any missing target, including when the other tissue’s SNP was returned, the workflow verifies the study ID and checks the missing targets with both a direct-only and a proxy-enabled association request (r² ≥ 0.8). Both requests must succeed and return empty arrays for an absence to be accepted. An HTTP error, invalid response, or returned follow-up record leaves the study unresolved. After these checks, the workflow commits the entire per-ID directory, including `target_status.csv` with one row per requested SNP. Returned rows are counted before allele harmonisation.

| File under `data/` | How to read it |
| --- | --- |
| `mr23_acquisition_status.csv` | One row for each of the 23 requested IDs. `success` means associations were returned. `no_data` means that no target returned a formatted record and both follow-up queries confirmed absence for all targets. `failed` means the request or response validation failed. `pending` means no confirmed result yet, for example after interruption or a rate limit. `returned_rows` counts pre-harmonisation records. |
| `HAS2_All_Outcomes_with_F_stat.partial.csv` | Estimates from the successful IDs when some IDs remain unresolved. If none returned usable data, the partial CSV has only its header. The process exits with an error so unattended runs can detect incomplete acquisition. |
| `HAS2_All_Outcomes_with_F_stat.csv` | Published by the workflow only when all requested IDs are classified as `success` or `no_data` and estimation/export succeeds. A pre-existing file with this name is preserved during a partial run. Use the status CSV and the explicitly named partial output for the current run. |
| `mr23_checkpoint/` | Working files for resume. Keep this folder and the status CSV together. Its file lock prevents concurrent writers. |

A transient failure is retried once after the initial pass. A detected rate limit or authentication error pauses further requests. After the indicated allowance resets or the credentials are corrected, rerun `Rscript TableS7_MR.r`. Resumption reuses saved successes and confirmed empty results, and requests only failed or pending IDs. A completed run removes any previous partial CSV. Files written during an interrupted run are reconciled against the saved per-ID responses at the next invocation. Retain the output of the last successfully completed invocation when interpreting reports.

The checkpoint records the GTEx input checksum, script checksums and R/package versions. To start a fresh collection after changing any of these, use a fresh checkout of the repository with the GTEx input CSV. No archived manuscript export is replaced by this workflow.

Acquisition completeness concerns the 23 IDs. A successful fresh run can have fewer than 46 estimates if records are absent or drop out during harmonisation. Compare estimates by GWAS ID and tissue.

The [archived MR results](figure6de/HAS2_All_Outcomes_with_F_stat_final.csv) give the published analysis output across the full set of outcomes. The archived entries for these 23 IDs have one Wald-ratio estimate for each of two tissues per ID. The archived results do not record the retained SNP on each row.
