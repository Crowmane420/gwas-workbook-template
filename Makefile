# Convenience targets for the GWAS workbook.
# Edit variables below or override them on the command line.

CONFIG ?= config/project.yaml
SAMPLES ?= data/samples.tsv
PHENOTYPES ?= data/phenotypes.tsv
TRAITS ?= DSI,Lesion_area,Fv_Fm,PI
REF ?= reference/genome.fa
GFF ?= reference/genes.gff3
THREADS ?= 8
PCS ?= 10

.PHONY: help prepare align call filter plink-qc phenotypes gwas summarize gemma annotate chmod

help:
	@echo "GWAS workbook targets:"
	@echo "  make prepare      Validate metadata and create manifests"
	@echo "  make align        Align FASTQs to reference"
	@echo "  make call         Joint-call variants with bcftools"
	@echo "  make filter       Filter raw BCF into primary/strict SNP sets"
	@echo "  make plink-qc     Convert to PLINK and run sample QC"
	@echo "  make phenotypes   Build PLINK phenotype file"
	@echo "  make gwas         Run PLINK2 GWAS with PCA covariates"
	@echo "  make summarize    Create GWAS plots and summary tables"
	@echo "  make gemma        Run optional GEMMA LMM for GEMMA_TRAIT"
	@echo "  make annotate     Map significant SNPs to nearby genes"

prepare:
	python3 scripts/01_prepare_inputs.py --config $(CONFIG) --check-files

align:
	scripts/02_align_reads.sh results/metadata/alignment_manifest.tsv $(REF) results/alignment logs/alignment 16 8 2G ILLUMINA

call:
	scripts/03_joint_call_bcftools.sh results/alignment/bam $(REF) results/variants logs/variant_calling $(THREADS) 20 20

filter:
	scripts/04_filter_variants.sh results/variants/raw_snps_indels.bcf results/variants/filtered logs/filtering $(THREADS)

plink-qc:
	scripts/05_convert_and_sample_qc.sh results/variants/filtered/gwas_primary.bcf results/variants/filtered/gwas_strict.bcf results/plink logs/plink $(THREADS)

phenotypes:
	python3 scripts/06_build_phenotype_file.py --fam results/plink/primary/gwas_primary.sampleqc.fam --samples $(SAMPLES) --phenotypes $(PHENOTYPES) --traits $(TRAITS) --out results/gwas/phenotypes.tsv

gwas:
	scripts/07_run_gwas_plink2.sh results/plink/primary/gwas_primary.sampleqc results/plink/strict/gwas_strict.sampleqc results/gwas/phenotypes.tsv $(TRAITS) results/gwas logs/gwas $(PCS) $(THREADS)

summarize:
	python3 scripts/08_plot_and_summarize_gwas.py --gwas-dir results/gwas --out-dir results/gwas/summary --alpha 0.05 --gws-threshold 5e-8

gemma:
	@test -n "$(GEMMA_TRAIT)" || (echo "Set GEMMA_TRAIT, e.g. make gemma GEMMA_TRAIT=Fv_Fm" && exit 1)
	scripts/09_run_gemma_lmm.sh results/plink/primary/gwas_primary.sampleqc results/gwas/phenotypes.tsv $(GEMMA_TRAIT) results/gemma/$(GEMMA_TRAIT) logs/gemma $(THREADS)

annotate:
	python3 scripts/10_annotate_candidates.py --snps results/gwas/summary/significant_snps.tsv --gff $(GFF) --window-bp 100000 --out results/annotation/candidate_genes_within100kb.tsv

chmod:
	chmod +x scripts/*.sh scripts/*.py

