# Methods and limitations

- Diploid biallelic dosages only. Missing calls are excluded from denominators; alternate allele frequency is alternate dosage sum divided by twice the called individual count. MAF is min(AF, 1-AF) across both groups.
- Default QC: overall call rate >=0.9, pooled MAF >=0.05, at least 10 called individuals in each group. Frequency tables include failed variants; association tables include passed variants only.
- Two-sided Fisher exact test compares carriers (dosage 1 or 2) to noncarriers (0) between A and B. This treats individuals, not alleles, as observations. Odds ratios can be zero, infinite or undefined for sparse tables. BH correction spans all tested variants.
- No ancestry, population structure, relatedness, batch, covariate, genotype uncertainty or differential missingness adjustment; independent individuals are assumed. These are exploratory statistics, not confirmatory genetic epidemiology. No HLA typing, phasing, VCF parsing or clinical annotation performed.
- Synthetic data include an intentionally different dosage distribution, a monomorphic variant and a high-missingness variant. No actual biological finding follows from the demo. No private input should be placed in a public repository.
