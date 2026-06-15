Transcriptomic Pathway Activity Identifies Molecularly Distinct IDH Wild-Type Glioblastoma Subgroups

Overview

This project investigates whether transcriptomic pathway activity patterns can identify molecularly distinct subgroups of IDH wild-type glioblastoma (GBM) with different mutation landscapes and clinical outcomes.

Using RNA-seq, somatic mutation, and clinical data from the TCGA GBM PanCan Atlas, I integrated transcriptomic and genomic information to characterize GBM subtypes and evaluate their prognostic significance. The analysis demonstrates that pathway activity captures biologically meaningful variation that cannot be explained by mutation status alone.

Dataset

* Source: TCGA GBM PanCan Atlas 2018 (cBioPortal)
* Data types: RNA-seq expression, somatic mutations, and clinical survival data
* Cohort: 120 aligned patients
* Final analysis cohort: 109 IDH wild-type GBM patients

Methods

Data Integration

* Alignment of RNA-seq, mutation, and clinical datasets
* Restriction to IDH wild-type patients to avoid prognostic confounding

Pathway Activity Inference

* PROGENy pathway activity scoring
* 14 signalling pathways inferred from RNA-seq data

Unsupervised Analysis

* Kaplan-Meier survival analysis
* Pearson correlation analysis
* k-means clustering for subtype discovery
* Mutation enrichment analysis using Fisher exact tests

Supervised Analysis

* Cox proportional hazards regression
* Elastic net regularized Cox regression
* Cross-validated concordance index (C-index) evaluation

Key Findings

* Identified three transcriptomic subtypes of IDH wild-type GBM with distinct pathway activity profiles.
* Discovered a genomic-transcriptomic discordance, where the subtype with the highest EGFR pathway activity had the lowest EGFR mutation frequency.
* Demonstrated that EGFR pathway hyperactivation can arise through PTEN loss and NF1 mutations, rather than direct EGFR mutations.
* Showed that integrating pathway activity and mutation data improves survival prediction compared with single-omic models.

Technologies

* R
* survival
* survminer
* glmnet
* maftools
* progeny
* ggplot2
* ComplexHeatmap
* dplyr

Repository Structure

GBM_survival_analysis.R     # Main analysis pipeline
GBM_survival_report.pdf     # Full project report
figures/                    # Generated figures and plots

References

* TCGA GBM PanCan Atlas (cBioPortal)
* Schubert et al., 2018. PROGENy: Perturbation-response genes reveal signaling footprints in cancer gene expression.
* Brennan et al., 2013. The Somatic Genomic Landscape of Glioblastoma.
* Verhaak et al., 2010. Integrated Genomic Analysis Identifies Clinically Relevant Subtypes of Glioblastoma.
