# Recalculate Table 2 from harmonized SNP coefficients

Run from the repository root with base R.

```sh
Rscript --vanilla table2/recalculate_table2.R table2/HAS2_FEV1FVC_harmonized.csv results/table2/HAS2_FEV1FVC_wald.csv
```

The input is the archived harmonized CSV for FEV1/FVC (ebi-a-GCST007431). Each row is a distinct single-SNP analysis for one tissue. The cultured fibroblast estimate also contributes to Figure 6D(a). The skeletal muscle estimate concerns FEV1/FVC and is reported in Table 2.

The script uses rows flagged mr_keep and checks alignment of both alleles. It computes the Wald ratio as the outcome coefficient divided by the signed exposure coefficient and the first-order standard error as the outcome SE divided by the absolute exposure coefficient. It computes a normal-approximation interval and two-sided Wald P value. This matches the single-instrument calculation in [TwoSampleMR v0.7.4](https://github.com/MRCIEU/TwoSampleMR/blob/v0.7.4/R/mr.R). The signed exposure uses the expression-lowering allele in both rows. The ratio is per unit higher normalized expression. The recorded outcome GWAS P value and the MR P value are separate quantities.

The accompanying log documents the original selection, clumping, extraction and harmonization run. Two local machine directory prefixes were removed for publication. This offline calculation starts from the resulting harmonized coefficients. The input covers one GWAS and supplies no proxy identity or allele-phase columns. The original unharmonized outcome allele labels are required for an independent check of every upstream allele decision.
