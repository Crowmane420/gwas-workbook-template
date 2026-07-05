# Reproducibility Checklist

Use this before publishing, sharing, or rerunning a GWAS project.

## Metadata

- [ ] `samples.tsv` has one unique `sample_id` per sequencing sample.
- [ ] `phenotypes.tsv` uses stable `phenotype_id` values.
- [ ] Every included sample has a phenotype mapping or is intentionally missing phenotype data.
- [ ] Excluded samples are documented with reasons.
- [ ] Trait units and directions are documented in `trait_manifest.tsv`.

## Reference

- [ ] Reference FASTA source and version are recorded.
- [ ] Gene annotation source and version are recorded.
- [ ] FASTA and GFF chromosome/scaffold names match.

## Alignment

- [ ] BWA read groups include clean `SM` sample names.
- [ ] Alignment software versions are recorded.
- [ ] Mapping-rate summaries are reviewed.
- [ ] Failed alignment samples are documented.

## Variant Calling

- [ ] Variant caller and parameters are recorded.
- [ ] Raw variant counts are recorded.
- [ ] Filtered primary and strict SNP counts are recorded.
- [ ] Filtering thresholds are justified.

## Sample QC

- [ ] Sample missingness threshold is recorded.
- [ ] Heterozygosity outlier rule is recorded.
- [ ] Relatedness threshold is recorded.
- [ ] Removed samples are listed.
- [ ] Alternate relatedness strategy is considered if sample size is small.

## GWAS

- [ ] Phenotype coverage per trait is reported.
- [ ] PCA covariate count is justified.
- [ ] Number of tests per model is recorded.
- [ ] Bonferroni threshold is recorded.
- [ ] Lambda GC is recorded.
- [ ] Manhattan and QQ plots are generated.
- [ ] Primary and strict results are compared.
- [ ] Optional LMM sensitivity is run for important traits.

## Lead SNPs

- [ ] Genotype counts are reported.
- [ ] MAF is reported.
- [ ] Effect size and standard error are reported.
- [ ] Phenotype-by-genotype plots are inspected.
- [ ] Rare-allele hits are marked as tentative.
- [ ] Candidate genes are interpreted conservatively.

