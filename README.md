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

## Repository Layout

### Tracked Files
- `AnalisisVCFs.py`: CLI pipeline for VCF filtering, GeneBe annotation, AlphaGenome scoring, and genotype merging.
- `procesar_parquet.py`: CLI pipeline for merging coverage, annotation metadata, and haplotype Parquet files.
- `config.example.json`: Template configuration file with generic placeholder paths, coordinates, and transcripts.
- `.env.example`: Template environment file for API credentials.
- `requirements.txt`: Python package dependencies.
- `.gitignore`: Excludes credentials, local configuration, virtual environments, notebooks, and all genomic/tabular data files.
- `README.md`: Project documentation.

### Ignored Local Files (Not Committed to Git)
- `.env`, `.netrc`: Local API keys and credentials.
- `config.json`: Local study-specific paths, genomic intervals, target transcripts, and cohort column names.
- `ArchivosVCFs/`, `CSVs/`, `Ficheros_Parquet/`: Input, intermediate, and output genomic/tabular datasets.
- `.venv/`, `.venv_ag/`, `.vscode/`, `*.ipynb`, `ruff.toml`: Local environments, IDE settings, and exploratory notebooks.

## Requirements

- **Python**: 3.12 or higher
- **External CLI tool**: [`bcftools`](https://samtools.github.io/bcftools/) (required for multiallelic splitting and INDEL normalization between VCF pipeline steps)
- **API access**:
  - [GeneBe](https://genebe.net/) account/API key (via `.env` or `~/.netrc`)
  - [AlphaGenome](https://deepmind.google.com/) API key (via `.env`)

## Setup

1. Create and activate a virtual environment, then install dependencies:

   ```bash
   python3 -m venv .venv
   source .venv/bin/activate
   pip install -r requirements.txt
   ```

   > **Note:** If `alphagenome` requires a separate virtual environment due to dependency constraints, you can run `--step alphagenome` from that environment independently.

2. Configure credentials:

   ```bash
   cp .env.example .env
   ```

   Edit `.env` and set `GENEBE_USERNAME`, `GENEBE_API_KEY`, and `ALPHAGENOME_API_KEY` (or configure GeneBe credentials in `~/.netrc`).

3. Configure local paths and study parameters:

   ```bash
   cp config.example.json config.json
   ```

   Edit `config.json` with your local input VCF paths, `target_regions`, `target_transcripts`, and any optional `extra_info_columns`.

## Usage

### 1. VCF Variant Analysis (`AnalisisVCFs.py`)

Run each stage sequentially using `--step`:

1. **Filter raw SNP and INDEL VCFs by genomic intervals:**

   ```bash
   python3 AnalisisVCFs.py --step filter-vcf
   ```

2. **Normalize and deduplicate sites with `bcftools` (for GeneBe annotation):**

   ```bash
   bcftools view -G ArchivosVCFs/genes_filtrados_INDELS.vcf \
     | bcftools norm -m -any \
     | bcftools view -e 'ALT="*"' \
     | bcftools annotate -x INFO -Ov -o ArchivosVCFs/variantes_unicas_limpias.vcf
   ```

3. **Annotate variants with GeneBe and filter rare variants (`AF < max_af`):**

   ```bash
   python3 AnalisisVCFs.py --step annotate
   ```

4. **Score rare variants with AlphaGenome:**

   ```bash
   python3 AnalisisVCFs.py --step alphagenome
   ```

5. **Normalize the sample-level VCF with `bcftools` (preserving genotypes):**

   ```bash
   bcftools norm -m -any ArchivosVCFs/genes_filtrados_INDELS.vcf \
     | bcftools view -e 'ALT="*"' \
     | bcftools annotate -x INFO -Oz -o ArchivosVCFs/variantes_con_muestras_norm.vcf.gz
   ```

6. **Aggregate AlphaGenome scores and merge carrier genotypes:**

   ```bash
   python3 AnalisisVCFs.py --step merge-genotypes
   ```

7. **Optional — Re-annotate specific target transcripts:**

   ```bash
   python3 AnalisisVCFs.py --step reannotate-tx
   ```

To inspect all CLI options:

```bash
python3 AnalisisVCFs.py --help
```

### 2. Parquet Integration (`procesar_parquet.py`)

Merge coverage, variant metadata, and haplotype summary tables using `config.json`:

```bash
python3 procesar_parquet.py
```

Optional overrides:

```bash
python3 procesar_parquet.py --config config.json --input-dir Ficheros_Parquet --extra-col "Cohort AF"
```

## Data Privacy & Git Hygiene

- **Never commit** `.env`, `.netrc`, `config.json`, VCFs, CSVs, or Parquet files containing patient identifiers, sample IDs, or unpublished cohort frequencies.
- Before pushing to a remote repository, verify tracked files with:

  ```bash
  git status --ignored -s
  ```
