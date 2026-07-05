# GWAS Workbook

This workbook shows the full analysis path from raw paired-end reads to interpretable GWAS loci. Run commands from the repository root.

The template assumes a diploid organism, paired-end whole-genome or reduced-representation sequencing, quantitative traits, and a reference genome. Adjust thresholds for your organism and study design.

## 0. Create The Environment

```bash
conda env create -f environment.yml
conda activate gwas-workbook
```

Check that the major tools are available:

```bash
bwa 2>&1 | head
samtools --version
bcftools --version
plink2 --version
gemma -h | head
python3 -c "import pandas, numpy, scipy, matplotlib"
```

## 1. Prepare Inputs

Copy the templates:

```bash
cp templates/samples.tsv data/samples.tsv
cp templates/phenotypes.tsv data/phenotypes.tsv
cp templates/trait_manifest.tsv data/trait_manifest.tsv
cp config/project.yaml config/my_project.yaml
```

Edit:

- `data/samples.tsv`: one row per sequencing sample.
- `data/phenotypes.tsv`: one row per phenotype sample/cultivar.
- `data/trait_manifest.tsv`: trait names and interpretation notes.
- `config/my_project.yaml`: reference paths, output paths, thresholds, and threads.

Place or symlink the reference FASTA and annotation:

```text
reference/genome.fa
reference/genes.gff3
```

Validate inputs and create the alignment manifest:

```bash
python3 scripts/01_prepare_inputs.py --config config/my_project.yaml --check-files
```

Expected outputs:

- `results/metadata/alignment_manifest.tsv`
- `results/metadata/sample_phenotype_map.tsv`
- `results/metadata/input_validation_report.txt`

Interpretation:

- The alignment manifest is the authoritative list of samples that will be aligned.
- Fix missing FASTQs, duplicate sample IDs, and phenotype mismatches before continuing.

## 2. Align Reads

```bash
scripts/02_align_reads.sh \
  results/metadata/alignment_manifest.tsv \
  reference/genome.fa \
  results/alignment \
  logs/alignment \
  16 8 2G ILLUMINA
```

Expected outputs:

- `results/alignment/bam/<sample>.sorted.bam`
- `results/alignment/bam/<sample>.sorted.bam.bai`
- `logs/alignment/<sample>.bwa.log`
- `logs/alignment/<sample>.samtools_sort.log`
- `logs/alignment/<sample>.flagstat.txt`

Interpretation:

- Review `flagstat.txt` files for mapping rate, properly paired rate, singleton rate, and discordant pairs.
- Very low mapping can indicate wrong reference, contamination, poor reads, or sample swaps.
- This script adds read groups (`@RG`) with `SM=<sample_id>`, which keeps downstream sample IDs clean.

## 3. Joint-Call Variants

```bash
scripts/03_joint_call_bcftools.sh \
  results/alignment/bam \
  reference/genome.fa \
  results/variants \
  logs/variant_calling \
  8 20 20
```

Expected outputs:

- `results/variants/bam_list.txt`
- `results/variants/raw_snps_indels.bcf`
- `results/variants/raw_snps_indels.bcf.csi`
- `results/variants/raw_snps_indels.stats.txt`

Interpretation:

- `raw_snps_indels.bcf` is not yet GWAS-ready.
- The raw callset can contain indels, multiallelic variants, low-depth variants, high-depth repetitive sites, and missing genotypes.

## 4. Filter Variants

```bash
scripts/04_filter_variants.sh \
  results/variants/raw_snps_indels.bcf \
  results/variants/filtered \
  logs/filtering \
  8
```

Default filters:

- SNPs only.
- Biallelic only.
- `QUAL >= 30`.
- Empirical INFO/DP between P5 and P95.
- Genotypes with `FORMAT/DP < 5` set to missing.
- Primary set: `MAF >= 0.03`, `F_MISSING <= 0.20`.
- Strict set: `MAF >= 0.05`, `F_MISSING <= 0.10`.

Expected outputs:

- `results/variants/filtered/gwas_primary.bcf`
- `results/variants/filtered/gwas_strict.bcf`
- `results/variants/filtered/depth_thresholds.tsv`
- `results/variants/filtered/filtering_criteria.txt`
- `results/variants/filtered/gwas_primary.stats.txt`
- `results/variants/filtered/gwas_strict.stats.txt`

Interpretation:

- Use the primary marker set for power.
- Use the strict marker set to check whether signals survive stronger filtering.
- Do not apply HWE by default in structured cultivar panels unless you have a specific reason.

## 5. Convert To PLINK And Run Sample QC

```bash
scripts/05_convert_and_sample_qc.sh \
  results/variants/filtered/gwas_primary.bcf \
  results/variants/filtered/gwas_strict.bcf \
  results/plink \
  logs/plink \
  8
```

Expected outputs:

- `results/plink/primary/gwas_primary.{bed,bim,fam}`
- `results/plink/strict/gwas_strict.{bed,bim,fam}`
- `results/plink/qc/strict_sample_missingness.smiss`
- `results/plink/qc/strict_het.het`
- `results/plink/qc/strict_king.kin0`
- `results/plink/qc/sample_qc_summary.tsv`
- `results/plink/qc/sample_qc_decisions.txt`
- `results/plink/primary/gwas_primary.sampleqc.{bed,bim,fam}`
- `results/plink/strict/gwas_strict.sampleqc.{bed,bim,fam}`

Interpretation:

- `F_MISS` is the proportion of missing genotypes per sample.
- Heterozygosity outliers can indicate contamination, inbreeding, or alignment/calling artifacts.
- KING kinship identifies duplicate-like, clonal, or closely related accessions.
- If relatedness pruning removes too many samples, compare strict pruning, duplicate-like pruning, and GEMMA LMM.

## 6. Build The PLINK Phenotype File

```bash
python3 scripts/06_build_phenotype_file.py \
  --fam results/plink/primary/gwas_primary.sampleqc.fam \
  --samples data/samples.tsv \
  --phenotypes data/phenotypes.tsv \
  --traits DSI,Lesion_area,Fv_Fm,PI \
  --out results/gwas/phenotypes.tsv
```

Expected outputs:

- `results/gwas/phenotypes.tsv`
- `results/gwas/phenotypes.coverage.txt`

Interpretation:

- Only samples with both genotypes and non-missing phenotype values contribute to a trait GWAS.
- Low phenotype coverage reduces power even if many genotyped samples are present.

## 7. Run PLINK2 GWAS

```bash
scripts/07_run_gwas_plink2.sh \
  results/plink/primary/gwas_primary.sampleqc \
  results/plink/strict/gwas_strict.sampleqc \
  results/gwas/phenotypes.tsv \
  DSI,Lesion_area,Fv_Fm,PI \
  results/gwas \
  logs/gwas \
  10 8
```

Expected outputs:

- `results/gwas/strict_pca10.eigenvec`
- `results/gwas/strict_pca10.eigenval`
- `results/gwas/gwas_primary_pc10.<trait>.glm.linear`
- `results/gwas/gwas_strict_pc10.<trait>.glm.linear`

Interpretation:

- PCA covariates control broad population structure.
- Compare no-PC, PC3, PC5, and PC10 models when signals look sensitive to structure.
- For small cohorts, too many PCs can reduce power or absorb real signal.

## 8. Plot And Summarize GWAS Results

```bash
python3 scripts/08_plot_and_summarize_gwas.py \
  --gwas-dir results/gwas \
  --out-dir results/gwas/summary \
  --alpha 0.05 \
  --gws-threshold 5e-8
```

Expected outputs:

- `results/gwas/summary/gwas_summary.tsv`
- `results/gwas/summary/gwas_top_hits.tsv`
- `results/gwas/summary/significant_snps.tsv`
- `results/gwas/summary/plots/*.manhattan.png`
- `results/gwas/summary/plots/*.qq.png`

Interpretation:

- The Bonferroni threshold is `0.05 / number_of_tests`.
- `p < 5e-8` is a common benchmark but may not match your marker count or organism.
- QQ plots should follow the diagonal except at the extreme tail if true associations exist.
- Large inflation (`lambda_gc` well above 1.1) suggests uncorrected structure, relatedness, batch effects, or artifacts.

## 9. Optional GEMMA LMM Sensitivity Analysis

Run this for the main trait or for any trait with strong or suspicious signals.

```bash
scripts/09_run_gemma_lmm.sh \
  results/plink/primary/gwas_primary.sampleqc \
  results/gwas/phenotypes.tsv \
  Fv_Fm \
  results/gemma/primary_fvfm \
  logs/gemma \
  8
```

Expected outputs:

- `results/gemma/primary_fvfm/Fv_Fm_kinship.cXX.txt`
- `results/gemma/primary_fvfm/Fv_Fm_lmm.assoc.txt`
- `logs/gemma/Fv_Fm.kinship.log`
- `logs/gemma/Fv_Fm.lmm.log`

Interpretation:

- GEMMA models relatedness with a kinship random effect.
- A signal that persists in PLINK GLM and GEMMA LMM is more credible.
- Lead SNP shifts across GLM/LMM are common in small, related, or structured panels and should be reported.

## 10. Annotate Candidate Genes

```bash
python3 scripts/10_annotate_candidates.py \
  --snps results/gwas/summary/significant_snps.tsv \
  --gff reference/genes.gff3 \
  --window-bp 100000 \
  --out results/annotation/candidate_genes_within100kb.tsv
```

Optional RNA-seq integration:

```bash
python3 scripts/10_annotate_candidates.py \
  --snps results/gwas/summary/significant_snps.tsv \
  --gff reference/genes.gff3 \
  --window-bp 100000 \
  --de-table data/differential_expression.tsv \
  --out results/annotation/candidate_genes_with_de.tsv
```

Interpretation:

- Candidate genes are genes near lead SNPs, not proven causal genes.
- Prioritize genes by proximity, LD support, known biological function, expression response, and consistency across models.

## 11. Minimum Reporting Checklist

Report:

- Reference genome build and annotation source.
- Number of raw samples, included samples, and phenotype-covered samples.
- Alignment summary and variant-calling software versions.
- Raw variant count and filtered primary/strict SNP counts.
- Site and genotype filters.
- Sample QC thresholds and samples removed.
- Relatedness handling strategy.
- GWAS model, covariates, number of tests, Bonferroni threshold.
- Manhattan/QQ plots and lambda GC.
- Top hits with MAF, genotype counts, beta, SE, p-value, and phenotype class plots.
- Whether signals replicate across primary/strict filters and GLM/LMM.
- Candidate-gene window and annotation source.

