# GWAS with Nextflow and docker
This repository contains a **minimal reproducible workflow** for performing a **Genome-Wide Association Study (GWAS)** using [Nextflow](https://www.nextflow.io/) and Docker.  
It uses a **mini simulated dataset** so that the workflow can be tested quickly without requiring large genomic data.

## 1. What is GWAS?

Genome-Wide Association Studies (GWAS) are a method to identify associations between genetic variants (usually SNPs) and traits (phenotypes).  
The general steps are:

1. **Genotype Data Preparation**  
   - SNPs are genotyped for many individuals, usually stored in PLINK binary format (`.bed`, `.bim`, `.fam`).  

2. **Phenotype Collection**  
   - Phenotype data (e.g., disease status, height, weight) is prepared in a simple text file.  

3. **Quality Control (QC)**  
   - Remove low-quality SNPs or individuals.  
   - Filter by call rate, Hardy-Weinberg equilibrium, or minor allele frequency.  

4. **Association Testing**  
   - Statistical tests are performed for each SNP against the phenotype.  
   - Tools like **PLINK** calculate p-values for SNP-trait associations.  

5. **Visualization**  
   - Results are visualized in a **Manhattan plot** (−log10(p-value) vs genomic position).  
   - A **QQ plot** can be used to evaluate the distribution of p-values.  

---

## 2. Workflow Overview

This demo workflow implements a simplified GWAS pipeline:

- **Step 1: Simulate or provide genotype + phenotype data**  
  - We use `plink2 --dummy` to create a small test dataset.  

- **Step 2: Association Testing**  
  - Run `plink2 --glm` with the genotype file and a random phenotype.  

- **Step 3: Visualization**  
  - Plot a Manhattan plot using R.  

- **Step 4: Annotation**  
  - Annotate SNPs below `--p_threshold` (default `5e-8`) with VEP.  
  - The phenotype is random, so usually no SNP passes and this step is skipped. Use a higher threshold, such as `--p_threshold 0.01`, to try it.  

---

## 3. Repository Structure

<img width="389" height="202" alt="Screenshot 2025-09-16 at 16 11 51" src="https://github.com/user-attachments/assets/e2c683c4-c123-4bce-9d0a-7a4ad74289a2" />


---

## 4. Requirements

- [Nextflow](https://www.nextflow.io/) (≥22.10)  
- [Docker](https://docs.docker.com/)  

---

## 5. Build Docker Image

     docker build -t gwas-demo:latest . 

--- 
## 6. Run the Workflow 
      nextflow run main.nf --outdir "./my_results" -with-docker gwas-demo:latest
--- 
## 7. References
- Purcell S, et al. (2007) PLINK: A tool set for whole-genome association and population-based linkage analyses.
- Tutorial on GWAS: https://www.ebi.ac.uk/training/online/courses/gwas-tutorial/
- Nextflow documentation: https://www.nextflow.io/docs/latest/index.html
- Ensembl VEP: https://www.ensembl.org/info/docs/tools/vep/index.html

## Workflow Diagram
```mermaid
flowchart TD
    A[Simulate Genotype and Phenotype] --> B[QC Genotype]
    B --> C[Association Testing - PLINK2]
    C --> D[Manhattan Plot Visualization]
    C --> E[Filter SNPs of Interest]
    E --> F[Variant Annotation - VEP]



