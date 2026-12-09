# Genomic Variant Analysis & Annotation Pipeline

A modular Python toolkit for filtering, normalizing, annotating, scoring, and summarizing genomic variants from VCF and Parquet datasets.

## Overview

The repository contains two independent workflows:

1. **VCF Variant Analysis (`AnalisisVCFs.py`)**
   - Filters raw SNP and INDEL VCF files by configurable genomic coordinates (`target_regions`).
   - Annotates normalized biallelic variants with **GeneBe** (`hg38`, Ensembl & RefSeq transcripts, MANE Select / canonical consequence prioritization, SO-term functional impact classification, ClinVar, ACMG, gnomAD, REVEL, SpliceAI, phyloP, and AlphaMissense).
   - Filters rare variants by reference population allele frequency (`max_af`).
   - Computes tissue-specific functional impact scores via **AlphaGenome** (`UBERON` biosample ontology condition, with automatic gRPC retry backoff).
   - Aggregates the maximum absolute AlphaGenome score per variant and merges sample-level heterozygous/homozygous carrier counts and sample IDs from normalized sample VCFs.
   - Optionally re-annotates selected genes against specific target Ensembl/RefSeq transcripts (`target_transcripts`).

2. **Parquet Variant Integration (`procesar_parquet.py`)**
   - Combines variant coverage, annotation metadata, and haplotype genotype matrices stored in Apache Parquet format.
   - Summarizes per-variant heterozygous (`1`) and homozygous alternative (`2`) carrier counts and sample lists.
   - Exports consolidated Parquet and CSV tables.

## Requirements

- **Python**: 3.12 or higher
- **External CLI tool**: [`bcftools`](https://samtools.github.io/bcftools/) (required for multiallelic splitting and INDEL normalization between VCF pipeline steps)
- **API access**:
  - [GeneBe](https://genebe.net/) account/API key (via `.env` or `~/.netrc`)
  - [AlphaGenome](https://deepmind.google.com/) API key (via `.env`)

