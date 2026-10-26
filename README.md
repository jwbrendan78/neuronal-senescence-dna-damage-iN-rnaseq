# neuronal-senescence-dna-damage-iN-rnaseq

Code associated with the manuscript:

**DNA damage drives a unique, Alzheimer’s disease-relevant senescent state in neurons**  
DOI: https://doi.org/10.64898/2026.04.02.716205

This repository contains RNA-seq, WGCNA, and RRHO analyses used to characterize neuronal senescence and its relevance to Alzheimer's disease.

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
- `scripts/single_cell/` - processing, clustering, annotation, and differential expression of single cell RNA-seq

---

## Python environment

Python dependencies used for the WGCNA notebooks are listed in `requirements.txt`.

```bash
pip install -r requirements.txt
```

---

## External datasets

External datasets used for comparison analyses were downloaded separately and are not included in this repository.

### Grubman 2019
- GSE138852_counts.csv.gz
- GSE138852_covariates.csv.gz

### Mertens 2021
- all.txt
- metadata.tsv

### ROSMAP
- 3 excitatory neuron `.rds` files (downloaded 2024-07-16)
- ROSMAP_clinical.xlsx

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
```

---

## Notes

- Raw FASTQ files and large intermediate datasets are not included in this repository.
- This repository reflects the analysis used for the manuscript.
- A tagged release will correspond to the final published version of the code.

## Authors and contributions

- **Jun-Wei Hughes** — primary analysis and code development
- **Fiona Senchyna** — contributed to analysis code and development
- **Kevin Schneider** — contributed to analysis code and development
- **Tyler A. U. Hilsabeck** — contributed to WGCNA analysis code
