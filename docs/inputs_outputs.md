# Inputs And Outputs

This file maps each workflow stage to its required inputs and expected outputs.

## Required Inputs

### `data/samples.tsv`

Columns:

- `sample_id`: clean unique genotype sample ID. Avoid spaces.
- `fastq_r1`: path to read 1 FASTQ.
- `fastq_r2`: path to read 2 FASTQ.
- `phenotype_id`: ID used in the phenotype table.
- `include`: `1` to include, `0` to exclude.
- `notes`: optional notes.

### `data/phenotypes.tsv`

Columns:

- `phenotype_id`: sample/cultivar identifier.
- One column per trait, for example `DSI`, `Lesion_area`, `Fv_Fm`, `PI`.

Use `NA` for missing values.

### `data/trait_manifest.tsv`

Documents each trait. This is for interpretation and manuscript clarity.

### `reference/genome.fa`

Reference genome FASTA. The alignment script creates missing BWA and Samtools indexes.

### `reference/genes.gff3`

Gene annotation used for candidate-gene mapping. Optional until the annotation step.

## Optional Inputs

### `data/differential_expression.tsv`

Optional RNA-seq differential-expression table for candidate prioritization.

Recommended columns:

- `gene_symbol`
- `min_padj_any_day`
- `max_abs_log2FC_any_day`
- one or more log2FC/padj columns

## Output Map

| Stage | Output | Meaning |
| --- | --- | --- |
| Prepare inputs | `results/metadata/alignment_manifest.tsv` | Samples that will be aligned |
| Prepare inputs | `results/metadata/input_validation_report.txt` | Counts and metadata problems |
| Alignment | `results/alignment/bam/*.sorted.bam` | Coordinate-sorted alignments |
| Alignment | `results/alignment/bam/*.sorted.bam.bai` | BAM indexes |
| Alignment QC | `logs/alignment/*.flagstat.txt` | Mapping and pairing summary |
| Joint calling | `results/variants/raw_snps_indels.bcf` | Raw cohort variant callset |
| Joint calling | `results/variants/raw_snps_indels.stats.txt` | Raw variant counts |
| Filtering | `results/variants/filtered/gwas_primary.bcf` | Primary GWAS SNP set |
| Filtering | `results/variants/filtered/gwas_strict.bcf` | Strict sensitivity SNP set |
| Filtering | `results/variants/filtered/depth_thresholds.tsv` | Empirical depth thresholds |
| PLINK conversion | `results/plink/primary/gwas_primary.{bed,bim,fam}` | Primary PLINK matrix |
| PLINK conversion | `results/plink/strict/gwas_strict.{bed,bim,fam}` | Strict PLINK matrix |
| Sample QC | `results/plink/qc/sample_qc_summary.tsv` | Missingness, heterozygosity, relatedness flags |
| Sample QC | `results/plink/qc/samples_fail_any.txt` | Samples removed before GWAS |
| Phenotypes | `results/gwas/phenotypes.tsv` | PLINK-compatible phenotype file |
| PCA | `results/gwas/strict_pca10.eigenvec` | PC covariates |
| GWAS | `results/gwas/*.glm.linear` | PLINK2 association results |
| Summary | `results/gwas/summary/gwas_summary.tsv` | Per-model significance summary |
| Summary | `results/gwas/summary/gwas_top_hits.tsv` | Top SNP per trait/model |
| Summary | `results/gwas/summary/significant_snps.tsv` | Significant or genome-wide suggestive SNPs |
| Plots | `results/gwas/summary/plots/*.png` | Manhattan and QQ plots |
| GEMMA | `results/gemma/**/*.assoc.txt` | Mixed-model association results |
| Annotation | `results/annotation/*.tsv` | Candidate genes near GWAS loci |

## Files To Commit

Commit:

- scripts
- docs
- config templates
- empty placeholder directories
- small example metadata templates

Do not commit:

- FASTQ/BAM/BCF/VCF/PLINK binary files
- generated plots/results
- reference genome files
- logs from full production runs

