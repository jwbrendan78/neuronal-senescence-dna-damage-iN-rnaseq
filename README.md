# neuronal-senescence-dna-damage-iN-rnaseq

Code associated with the manuscript:

**DNA damage drives a unique, Alzheimer’s disease-relevant senescent state in neurons**  
DOI: https://doi.org/10.64898/2026.04.02.716205

---

## Data

RNA-seq data used in this study are available from GEO:

- **Accession:** GSE329677  
- **Link:** https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE329677

---

## Repository structure

- `scripts/main/` — main RNA-seq analyses (iN vs fibroblast comparisons)
- `scripts/wgcna/` — WGCNA preprocessing, module detection, and network analyses
- `scripts/external_datasets/` — reanalysis of published datasets (e.g., Grubman 2019, Mertens 2021, ROSMAP)
- `scripts/rrho/` — RRHO comparisons across DEG signatures

---

## How to run

This repository contains downstream RNA-seq analysis scripts used after transcript quantification.

### 1. Quantify RNA-seq reads

Raw FASTQ files were processed using `nf-core/rnaseq` with Salmon quantification:

```bash
nextflow run nf-core/rnaseq -r 3.14.0 -profile docker \
  --input /path/to/samplesheet_local.csv \
  --outdir /path/to/results/rnaseq_salmon_fastqc_notrim \
  --pseudo_aligner salmon \
  --skip_alignment \
  --skip_trimming \
  --fasta /path/to/GRCh38.primary_assembly.genome.fa.gz \
  --gtf /path/to/gencode.v49.primary_assembly.annotation.gtf.gz \
  --max_cpus 8 \
  --max_memory 20.GB \
  -resume
