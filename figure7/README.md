# Figure 7 and supplementary Tables S3 and S4

Run these commands from the repository root. The three R entry points accept the same optional screening directory. Python 3.8+ (standard library) handles acquisition, validation and table export. R with ggplot2, dplyr, scales and ggrepel draws the panels. If R cannot locate your Python, set FIG7_PYTHON locally to the full interpreter path.

## Trait selection for the published screen

The [submitted search terms](phewas_selection_terms.txt) list all 56 terms. We used case-insensitive substring matching on OpenGWAS trait names and required a reported sample size of at least 10,000. For example, `flu` matched “Number of fluid intelligence questions attempted within time limit” (`ukb-b-2988`). The published Bonferroni denominators count distinct eligible datasets that returned an association for each variant: 1,631 for the cultured fibroblast variant rs34048318 and 1,590 for the skeletal muscle variant rs10505411.

## Reanalyse the archived checkpoint offline

The authors' saved [OpenGWAS checkpoint](../data/screening/rs34048318_rs10505411_GWAS_Checkpoint.csv) is included in `data/screening/`. It contains study-level summary association records. Its SHA-256 is `d703b99ab6910676d219c966ab78262d2939ae141e5afa3653eb525b2b612ed1`. A fresh API run can return different results. The token is only needed for fresh acquisition.

```sh
Rscript --vanilla Fig7_2_PheWAS_Alignment_Export.r
Rscript --vanilla Fig7_3_VolcanoPlot_LogX.r
```

If the extraction command is run in the supplied archive directory, it verifies the checksum and reuses the saved response. The second command prepares the points from the original CSV again before plotting. Both steps write into the screening directory. Tables and plot inputs can also be generated directly using `python figure7/prepare.py`.

| Target SNP | HAS2-lowering / other allele | Returned datasets (Bonferroni denominator) | Plotted | Nominal P < 0.05 | Adjusted P < 0.05 |
| --- | --- | ---: | ---: | ---: | ---: |
| rs34048318, cultured skin fibroblasts | A / C | 1631 | 1631 | 67 | 1 |
| rs10505411, skeletal muscle | G / A | 1590 | 1589 | 134 | 0 |

Read `figure7_counts.csv`, `figure7_exclusions.csv`, the two `Supplemental_Table_*.csv` files and the panel PDFs/PNGs in the same directory. The exclusion table records the original invalid P = 1.02676 for rs10505411 in ebi-a-GCST007236. Counts are computed from the checkpoint. The dashed lines use 0.05 divided by the number of unique returned dataset IDs for that SNP, including the invalid P row. The figure and nominally significant tables require a finite 0 < P <= 1. Check any zero P in new data for precision/underflow against the source before interpreting that screen.

The archived responses contain proxy metadata on every row. For each row the code checks the target SNP and both target alleles, proxy identity, the two allele pairs and their phase correspondence. The same target/proxy pair must have a consistent mapping across records. The reported beta is already on the reported target effect allele. Use its sign directly if the effect allele is the lowering allele, and reverse it once if the opposite allele is the lowering allele. The plot input includes the corresponding proxy allele. Incomplete or incompatible phase information and duplicate SNP/study pairs stop processing. These checks verify the archived mappings internally. They do not independently estimate LD. The observed associations are GWAS effects per copy of the lowering allele.

## Optional new acquisition

Set `OPENGWAS_JWT` in your local environment. Use a fresh, separate directory so the original checkpoint and old done log are preserved. For example:

```sh
Rscript --vanilla Fig7_1_PheWAS_Extraction.r data/screening_live
Rscript --vanilla Fig7_2_PheWAS_Alignment_Export.r data/screening_live
Rscript --vanilla Fig7_3_VolcanoPlot_LogX.r data/screening_live
```

The first command freezes the keyword- and sample-size-selected dataset IDs and batch assignments in `figure7_batches/selected_datasets.csv`. For each batch it requires a successful HTTP response containing an association array. It checks the returned IDs and writes a temporary CSV before atomically publishing the batch CSV. Only the published batch CSV marks those IDs complete. A successful empty array produces a header-only batch. A failed request, malformed response or failed batch write stops the run. Re-run the identical command in the same directory to resume. After all batches succeed it creates the combined checkpoint and an ID-level acquisition status CSV. If saving the combined CSV fails, re-running rebuilds it from the committed batch files without adding duplicate rows. A concurrent writer is refused. Old `GWAS_Done_IDs.txt` files are never used for resumption.

The query requests both target variants with proxies enabled, r-squared >= 0.8, target-allele alignment, palindromes enabled and a MAF threshold of 0.3. When the API omits a proxy flag, the collector requires matching direct-only evidence before assigning direct status. No credentials are written to output. The reanalysis of the archived checkpoint can be checked independently of current API availability.
