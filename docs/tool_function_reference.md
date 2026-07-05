# Tool And Command Reference

This reference explains the major commands and options used in the workbook.

## BWA

### `bwa index reference.fa`

Builds FM-index files needed before alignment.

### `bwa mem`

Aligns sequencing reads to the reference genome.

Important options:

- `-t`: number of alignment threads.
- `-R`: read-group string. The `SM` field becomes the sample name in downstream variant calling.

Example read group:

```text
@RG\tID:Sample_001\tSM:Sample_001\tPL:ILLUMINA
```

Why it matters:

- Without read groups, bcftools may use BAM file paths as sample names.
- Clean sample names make PLINK phenotypes and covariates much easier to manage.

## Samtools

### `samtools faidx reference.fa`

Creates a FASTA index (`.fai`) so tools can access reference regions efficiently.

### `samtools sort`

Sorts alignments by genomic coordinate and writes a BAM file.

Important options:

- `-@`: number of threads.
- `-m`: memory per sorting thread.
- `-o`: output BAM path.

### `samtools index`

Creates `.bai` index files for coordinate-sorted BAMs.

### `samtools flagstat`

Produces alignment QC counts:

- total reads
- mapped reads
- properly paired reads
- singleton reads
- discordant chromosome mappings

Use this to identify failed samples before variant calling.

## bcftools

### `bcftools mpileup`

Summarizes aligned reads at each genomic position across all BAMs.

Important options:

- `--fasta-ref`: reference genome FASTA.
- `--bam-list`: file listing BAM paths.
- `--min-MQ`: minimum mapping quality for reads.
- `--min-BQ`: minimum base quality for bases.
- `--annotate FORMAT/DP,FORMAT/AD,INFO/AD`: records depth and allele-depth fields.
- `--output-type u`: uncompressed BCF stream, useful for piping to `bcftools call`.

### `bcftools call`

Calls genotypes/variants from mpileup likelihoods.

Important options:

- `--multiallelic-caller`: calls multiallelic variants in the raw callset.
- `--variants-only`: emits variant sites only.
- `--output-type b`: writes compressed BCF.

### `bcftools view`

Subsets and filters BCF/VCF records.

Examples:

- `-v snps`: keep SNPs only.
- `-m2 -M2`: keep biallelic sites only.
- `-i 'QUAL>=30'`: include records matching an expression.
- `-Ob`: output compressed BCF.

### `bcftools query`

Extracts fields from BCF/VCF files.

Example:

```bash
bcftools query -f '%INFO/DP\n' input.bcf
```

This extracts total site depth so empirical depth filters can be estimated.

### `bcftools +setGT`

Plugin that changes genotypes matching a condition.

Example:

```bash
bcftools +setGT input.bcf -- -t q -n . -i 'FMT/DP<5'
```

Meaning:

- `-t q`: target genotypes selected by query.
- `-n .`: set selected genotypes to missing.
- `-i 'FMT/DP<5'`: select genotypes with depth below 5.

### `bcftools +fill-tags`

Plugin that calculates INFO tags after filtering or genotype edits.

Used tags:

- `MAF`: minor allele frequency.
- `F_MISSING`: fraction of missing genotypes.
- `AC`: allele count.
- `AN`: allele number.

### `bcftools stats`

Summarizes sample count, SNP count, indel count, multiallelic count, and other callset metrics.

### `bcftools index --csi`

Indexes BCF files for random access.

## PLINK2

### `plink2 --bcf input.bcf --make-bed`

Converts BCF/VCF to PLINK binary format.

Outputs:

- `.bed`: genotype matrix.
- `.bim`: variant metadata.
- `.fam`: sample metadata.

Important options:

- `--allow-extra-chr`: allows nonstandard chromosome or scaffold names.
- `--set-missing-var-ids '@:#:$r:$a'`: creates IDs from chromosome, position, ref, and alt if IDs are missing.

### `plink2 --missing sample-only`

Calculates missing genotype rate per sample.

Output:

- `.smiss` with `F_MISS`.

### `plink2 --indep-pairwise 50 5 0.2`

LD-prunes variants for PCA, heterozygosity, and relatedness calculations.

Parameters:

- `50`: window size in variants.
- `5`: step size.
- `0.2`: pairwise LD r2 threshold.

Outputs:

- `.prune.in`: variants retained.
- `.prune.out`: variants excluded.

### `plink2 --het`

Calculates heterozygosity/inbreeding coefficient estimates.

Use this to detect samples with unusually high or low heterozygosity.

### `plink2 --make-king-table`

Estimates pairwise KING kinship.

Output:

- `.kin0` table with pairwise kinship.

Common thresholds:

- `> 0.354`: duplicate-like or near-identical.
- `> 0.177`: first-degree-like relatedness.

### `plink2 --pca 10`

Computes top principal components from genotype data.

Outputs:

- `.eigenvec`: sample PC coordinates.
- `.eigenval`: variance captured by PCs.

Use PCs as covariates to control population structure.

### `plink2 --glm`

Runs association tests.

Important options:

- `--pheno`: phenotype file.
- `--pheno-name`: trait column names.
- `--covar`: covariate file, often PCA eigenvectors.
- `--covar-variance-standardize`: standardizes covariates.
- `hide-covar`: do not print covariate rows in result tables.
- `cols=+a1freq,+beta,+se,+p`: include allele frequency, effect, standard error, and p-value.

For quantitative traits, PLINK2 writes `.glm.linear` files.

## GEMMA

### `gemma -gk 1`

Computes a centered relatedness/kinship matrix from genotype data.

Output:

- `.cXX.txt`

### `gemma -lmm 4`

Runs linear mixed-model GWAS with the supplied kinship matrix.

Important options:

- `-bfile`: PLINK binary prefix.
- `-k`: kinship matrix.
- `-c`: optional covariate file.
- `-outdir`: output directory.
- `-o`: output prefix.

Interpretation:

- LMM results are useful sensitivity checks when samples are related or structured.
- If GLM and LMM disagree, report both and avoid overclaiming.

## Python Scripts

### `01_prepare_inputs.py`

Validates metadata and writes alignment manifests.

### `qc_sample_decisions.py`

Combines missingness, heterozygosity, and KING relatedness into pass/fail sample QC decisions.

### `06_build_phenotype_file.py`

Builds a PLINK phenotype file from `.fam`, sample metadata, and phenotype table.

### `08_plot_and_summarize_gwas.py`

Reads `.glm.linear` files, estimates Bonferroni thresholds and lambda GC, and creates Manhattan/QQ plots.

### `10_annotate_candidates.py`

Maps significant SNPs to genes within a fixed base-pair window using GFF3 annotation.

