# Additional 11 outcomes in Supplementary Table S9

## Check the submitted results offline

Open [submitted_22_decisions.csv](submitted_22_decisions.csv). It has one row for each of the [11 GWAS IDs](outcomes.csv) in each of two tissues. The [submitted MR export](../figure6de/HAS2_All_Outcomes_with_F_stat_final.csv) supplies 18 Wald estimates. For height, body mass index, heel bone mineral density T-score and forced vital capacity, the archive contains only the fibroblast estimate. The four skeletal muscle rows are marked `not_reported`, with stage and reason `unverified`. No estimate corresponds to a blank coefficient. The archived summary does not identify the retained SNP or its proxy for each row. These historical SNP fields are therefore blank.

From the repository root, the following optional check rebuilds the 22 rows in memory from the archived export and compares them to this file. It uses only Python 3.8+ and the standard library.

```sh
python table_s9_11/run.py
```

## Record decisions in a fresh live analysis

Use Python 3.8+ and R with TwoSampleMR, ieugwasr (>=1.1.0), dplyr, readr, tidyr, httr and jsonlite. The manuscript used TwoSampleMR 0.7.4. Set `OPENGWAS_JWT` locally for acquisition. Run the existing entry point from the repository root with the supplied GTEx Portal CSV in `data/`. If needed, set `MR11_PYTHON` to the full path of your Python interpreter.

```sh
Rscript TableS9_MR_Additional_11_Outcomes.r
```

The script selects and clumps eQTLs with the original thresholds (10,000 kb, r² = 0.01), requests target variants with the existing TwoSampleMR direct/proxy settings, harmonises both alleles with action 2, and runs the package's MR estimator. An empty extractor result is checked against the GWAS metadata and direct/proxy association queries before recording absence for a missing target. A conflicting follow-up association leaves acquisition unresolved for retry. Conflicting F statistics for one tissue and SNP stop preparation before estimation.

| File in `data/` | How to read it |
| --- | --- |
| `HAS2_Additional_11_decisions.csv` | All 22 decisions for a completed live run. Each gives GWAS ID, tissue, clumped/returned/retained target SNPs, reported target-to-proxy mappings when available, inclusion status, stage and reason. A blank proxy field means no distinct proxy was identified in the returned metadata. |
| `HAS2_Additional_Outcomes.csv` | Complete results of the live run. The first 12 columns preserve the previous export layout. The remaining columns identify the exposure, GWAS ID and single retained SNP where applicable. For these quantitative outcomes, use `b` and `se` on the source GWAS scale. The historical `or*` columns contain exponentiated coefficients. |
| `HAS2_Additional_11_decisions.partial.csv`, `HAS2_Additional_Outcomes.partial.csv` | Decisions and available estimates when a stage fails or work is pending. A nonzero exit status means the run is incomplete. A prior completed CSV is preserved. |
| `mr11_checkpoint/run_status.txt` | Read the two final CSVs together after this marker says `complete`. A run interrupted during file output can leave `in_progress` or `partial`. Rerun the same command to rebuild the output pair. |

The program retries ordinary acquisition failures once in the same invocation. Authentication and rate-limit errors pause requests. Fix the credentials or wait for the allowance to reset, then run the same command. Keep `mr11_checkpoint/` with the outputs. Committed responses and completed studies are reused. Failed tissue computations are retried from the saved study response. An OS-managed lock prevents concurrent writers. A fresh repository copy is needed for a new collection or changed inputs, code or software versions.

For a given GWAS ID, the checkpoint includes `associations.rds` (unharmonised records and any follow-up probes). For a completed study, `complete/harmonised.csv` is written when harmonisation returned rows and records coefficients, standard errors, effect and other alleles, available proxy fields, and keep/exclusion flags. The study-level audit includes the stages `instrument_selection`, `acquisition`, `harmonisation`, and `estimation`. Operational failures remain `failed`; `reason=not_attempted` identifies work deferred by an earlier failed request. A successfully completed new analysis can have a different count of estimates from the archived 18. Current responses cannot establish the reasons for the historical four missing estimates.
