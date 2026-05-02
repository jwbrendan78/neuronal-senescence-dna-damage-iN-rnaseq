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

## Notes

- Raw FASTQ files and large intermediate datasets are not included in this repository.
- Scripts currently contain local file paths and may require modification before running on other systems.
- This repository reflects the analysis used for the manuscript; a tagged release will correspond to the final published version.
