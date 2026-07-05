# GWAS Workbook Template

This repository is a reusable workbook for running a sequencing-based GWAS from raw paired-end reads through candidate-gene interpretation.

It is based on a complete workflow using BWA, Samtools, bcftools, PLINK2, GEMMA, and Python. It intentionally does not store raw data or generated results. Put project data in `data/`, `reference/`, and `results/`; those directories are ignored by git.

## Workflow At A Glance

1. Create the software environment.
2. Prepare sample and phenotype metadata.
3. Align paired-end reads to a reference genome.
4. Joint-call variants across all samples.
5. Filter variants into primary and strict GWAS marker sets.
6. Convert variants to PLINK format.
7. Run sample QC, PCA, and relatedness checks.
8. Run GWAS for each quantitative trait.
9. Plot Manhattan and QQ plots, summarize significant SNPs.
10. Run optional GEMMA mixed-model sensitivity analysis.
11. Annotate loci and prioritize nearby candidate genes.

## Quick Start

```bash
conda env create -f environment.yml
conda activate gwas-workbook

cp templates/samples.tsv data/samples.tsv
cp templates/phenotypes.tsv data/phenotypes.tsv
cp templates/trait_manifest.tsv data/trait_manifest.tsv
cp config/project.yaml config/my_project.yaml
```

Edit `config/my_project.yaml` and the files in `data/`.

Then follow [docs/workbook.md](docs/workbook.md) step by step.

## Repository Layout

```text
config/       Project configuration templates
templates/    Example input tables
scripts/      Reusable workflow scripts
docs/         Workbook, input/output map, interpretation guide
data/         User-provided metadata and raw-data links, ignored by git
reference/    Reference FASTA/GFF files, ignored by git
results/      Generated analysis outputs, ignored by git
logs/         Runtime logs, ignored by git
```

## Main Inputs

- Paired-end FASTQ files for each genotype sample.
- Reference genome FASTA indexed for BWA/Samtools.
- Sample manifest linking sample IDs to FASTQ paths.
- Phenotype table with one row per sample/cultivar and one column per trait.
- Optional GFF/GTF gene annotation for candidate-gene mapping.
- Optional RNA-seq differential-expression table for prioritization.

## Main Outputs

- Sorted/indexed BAM files and mapping QC summaries.
- Raw joint BCF/VCF variant callset.
- Primary and strict filtered SNP sets.
- PLINK binary marker matrices.
- Sample QC decisions, PCA, and relatedness tables.
- GWAS association tables for each trait.
- Manhattan plots, QQ plots, top-hit summaries, and significant-SNP tables.
- Optional GEMMA LMM sensitivity outputs.
- Candidate genes near lead SNPs.

## Notes

- This template uses clean sample IDs and adds read groups during alignment. This prevents downstream tools from using full BAM paths as sample IDs.
- The default filters are conservative starting points. Adjust them for your organism, sequencing depth, sample size, and marker density.
- Treat rare-allele GWAS hits cautiously, especially when the minor genotype class has fewer than 5-10 samples.

