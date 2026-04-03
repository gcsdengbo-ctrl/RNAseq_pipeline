# DPHV-LM Bulk RNA-seq Analysis Pipeline

## Introduction
This repository contains an automated R script for analyzing bulk RNA-seq data derived from the Dynamic Perfusable Human Vascularized Liver Module (DPHV-LM). This pipeline is primarily designed to compare the transcriptomic profiles of cells cultured under dynamic perfusion conditions (PERFUSED, C1) versus standard static 3D conditions (STATIC, C2).

The script performs differential gene expression analysis based on a negative binomial distribution model. It also integrates pathway enrichment analysis (Over-Representation Analysis and GSEA) along with a custom visual rendering engine.

## Dependencies
This code requires an R environment with the following packages installed:
* **Core Analysis:** `DESeq2` (Differential Expression), `clusterProfiler`, `DOSE` (Enrichment Analysis)
* **Data Wrangling:** `dplyr`, `stringr`, `readxl`, `openxlsx`
* **Graphic Rendering:** `ggplot2`, `cowplot`
* **Database:** `org.Hs.eg.db`

## Input Format
1. **Expression Matrix (.xlsx):** An Excel file containing raw count values. It must include a gene column named "Name" and corresponding sample columns: "A1", "A2", "A3" (representing the perfused group) and "B1", "B2", "B3" (representing the static group).
2. **Custom Gene Set Database (.txt):** A tab-separated text file used for background mapping in the GSEA analysis.

## Usage
This script is designed to be executed via the Command Line Interface (CLI) and strictly requires 4 input arguments:

```bash
Rscript DPHV-LM-bulkseq.R <input_expression.xlsx> <database.txt> <output_results.xlsx> "<Target_Pathway_Name>"
