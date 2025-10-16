# Project Title: Omics Data Analysis and Plots
## Course: BIOL5379 Data Exploration for Bioinformatics (MSc Bioinformatics)

# 🧬 Bulk RNA-seq Analysis of Cellular Senescence and Mitochondrial Depletion

## Overview
This project investigates transcriptomic changes in **human IMR90 fibroblasts** under three experimental conditions:

1. **Proliferating cells (prolif)** – actively dividing fibroblasts  
2. **Replicative senescent cells (senes)** – aged fibroblasts that have exited the cell cycle  
3. **Replicative senescent cells with mitochondrial depletion (senes_MtD)** – senescent fibroblasts completely lacking mitochondria  

Each condition includes **three biological replicates**, for a total of **nine RNA-seq samples**.

Cellular **senescence** is characterized by irreversible growth arrest and extensive transcriptional remodeling, often involving activation of inflammatory and stress-response pathways.  
Since mitochondria regulate metabolism, redox signaling, and energy production, their depletion provides insight into how mitochondrial function contributes to senescence-associated gene expression.  
By comparing proliferating, senescent, and mitochondria-depleted senescent fibroblasts, this project explores the relationship between **cellular aging**, **metabolic state**, and **immune signaling**.

---

## ⚙️ Running the Analysis

All files containing the functions and datasets should be located in the **current working directory**.
This script will automatically call **`omics_functions.R`**, which contains the helper functions used for data handling, statistical analysis, and visualization.

---

## 📊 Data and Analysis Summary

The dataset includes:

* An **expression table** of gene counts
* **Three differential expression tables** for pairwise comparisons
* A **background file** and **sample sheet** describing sample metadata

The analysis performs:

* Quality control and normalization
* Differential expression testing
* Visualization and biological interpretation

## 🧠 Results Summary

* **Global analysis** showed substantial transcriptomic differences between **proliferating**, **senescent**, and **mitochondria-depleted senescent** fibroblasts.
* **Pathway analysis** revealed that highly differentially expressed genes were primarily involved in **cell and nuclear division**.
* **Gene signature analysis** demonstrated that **immune system pathways** were **upregulated** in senescent cells.
* **Senescent vs. proliferating** comparisons highlighted genes related to **cell division** and **inflammatory immune responses**.
* **Senescent vs. mitochondria-depleted senescent** comparisons emphasized genes linked to **cellular responses to hypoxia** and **inflammation**.

These results suggest that fibroblast senescence involves major transcriptional reprogramming, and mitochondrial depletion further alters inflammatory and metabolic gene expression patterns.

---
