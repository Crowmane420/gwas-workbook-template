# Interpretation Guide

This guide explains how to interpret common outputs and where to be cautious.

## Alignment QC

Check `logs/alignment/*.flagstat.txt`.

Good signs:

- High mapped read percentage.
- High properly paired percentage.
- Low singleton rate.

Warning signs:

- One sample has much lower mapping than the rest.
- High singleton or discordant-pair rates.
- Very different BAM sizes among samples.

Possible causes:

- Poor sequencing quality.
- Wrong reference genome.
- Contamination.
- Sample mix-up.
- Library-preparation problems.

## Variant Filtering

Primary marker set:

- Keeps more SNPs.
- Better power.
- More vulnerable to noisy variants.

Strict marker set:

- Fewer SNPs.
- Lower missingness and higher MAF.
- Better robustness check.

Interpret a locus as stronger when it appears in both primary and strict analyses.

## Sample Missingness

High `F_MISS` means many genotypes are unavailable for that sample.

Potential causes:

- Low coverage.
- Poor alignment.
- Different library protocol.
- Sample contamination.
- Strong divergence from reference.

Samples with high missingness can create false associations if missingness correlates with phenotype or population group.

## Heterozygosity

Outliers can indicate:

- Contamination or mixed samples: unusually high heterozygosity.
- Inbreeding or clonal material: unusually low heterozygosity.
- Variant-calling artifacts.

Use heterozygosity together with missingness and relatedness, not in isolation.

## Relatedness

KING kinship estimates pairwise relatedness.

Rules of thumb:

- `kinship > 0.354`: duplicate-like or near-identical accessions.
- `kinship > 0.177`: first-degree-like relatedness.

Options:

- Strict pruning: remove one sample from every related pair above `0.177`.
- Duplicate-like pruning: remove only near-identical pairs above `0.354`.
- Mixed model: keep more samples but model kinship with GEMMA.

For small panels, strict pruning can remove too many samples. In that case, report sensitivity results.

## PCA

PCA summarizes population structure.

Use:

- PC scatter plots to inspect clusters.
- PCs as GWAS covariates.
- Trait-PC correlations to check whether phenotype follows structure.

Caution:

- Too few PCs can leave confounding.
- Too many PCs can reduce power or absorb biological signal.
- In small cohorts, PC choices can materially change results.

## Manhattan Plots

Each point is a SNP. The y-axis is `-log10(P)`.

Interpretation:

- A sharp peak above the Bonferroni line suggests a candidate locus.
- Many peaks across the genome can indicate polygenicity, structure, or inflation.
- Isolated single-SNP hits should be inspected carefully.

## QQ Plots And Lambda GC

QQ plots compare observed p-values to expectation under no association.

Good pattern:

- Most points follow the diagonal.
- Only the extreme tail deviates upward.

Bad pattern:

- Broad early deviation upward: inflation.
- Points below the diagonal: overcorrection or low power.

Lambda GC:

- Around 1.0: calibrated.
- Above 1.1: possible inflation.
- Below 1.0: possible overcorrection or conservative tests.

## Significant SNPs

For each lead SNP, inspect:

- p-value and Bonferroni threshold.
- Effect size and standard error.
- Minor allele frequency.
- Genotype counts.
- Phenotype distribution by genotype.
- Missingness by genotype.
- Whether the SNP survives strict filtering.
- Whether nearby SNPs support the same locus.
- Whether GEMMA LMM supports the same locus.

Rare-allele warning:

- A SNP carried by only 3-5 heterozygotes can produce a very small p-value if those samples have extreme phenotypes.
- Report genotype counts explicitly.
- Treat these as candidate signals requiring validation.

## Trait-Specific Interpretation

If one trait has significant GWAS hits and others do not:

- Check phenotype coverage per trait.
- Check trait distribution and outliers.
- Check whether null traits are underpowered.
- Do not interpret null results as absence of genetic architecture unless power is adequate.

## Candidate Genes

Genes near lead SNPs are candidates, not causal proof.

Prioritization evidence:

- Close to lead SNP or inside LD-defined locus.
- Known biological function relevant to trait.
- Differentially expressed in relevant tissue/time/condition.
- Consistent with direction of phenotype effect.
- Supported by multiple models or marker filters.
- Supported by haplotype or local LD structure.

Avoid:

- Claiming the nearest gene is causal without evidence.
- Ignoring gene-dense regions.
- Ignoring model-dependent lead shifts.

## Recommended Validation

Best next steps after discovery:

- Independent population validation.
- Targeted genotyping of lead SNPs.
- Inspect read alignments around lead loci.
- Confirm genotype calls for rare alleles.
- Test haplotypes across the locus.
- Functional validation for top candidate genes.

