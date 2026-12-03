# E. coli AMR Predictor

An end-to-end R pipeline, LASSO machine learning classifier, and interactive Shiny visualizer for analyzing antimicrobial resistance (AMR) in *Escherichia coli* genomes from [BV-BRC](https://www.bv-brc.org/) and predicting resistance phenotypes from AMR gene presence/absence.

## Dataset Summary

- **Source:** [BV-BRC](https://www.bv-brc.org/) AMR phenotype table (`PATRIC_genomes_AMR.txt`), genome metadata (`genome_metadata`), and specialty-gene API (`sp_gene`, `"Antibiotic Resistance"` records from ARDB, CARD, NDARO, and PATRIC).
- **Cleaned *E. coli* records:** 6,652 genome × antibiotic records across 3,826 unique genomes (excluding *Shigella*; 17 conflicting duplicates flagged).
- **Balanced model sample:** 3,236 modelling-ready records across **1,482 unique genomes** spanning **22 countries** (collection years **2007–2018**).
- **AMR gene annotations:** 350,294 specialty-gene records covering all **1,482 / 1,482** sampled genomes and **890 unique gene/product features**.

| Antibiotic | Susceptible (0) | Resistant (1) | Sampled Total |
|---|---:|---:|---:|
| Ampicillin | 500 | 500 | 1,000 |
| Ceftriaxone | 332 | 327 | 659 |
| Gentamicin | 543 | 457 | 1,000 |
| Tetracycline | 205 | 372 | 577 |

## Model Performance (Held-Out 25% Test Set)

Each antibiotic is modelled independently with L1-regularized (LASSO) logistic regression (`glmnet::cv.glmnet`, `alpha = 1`, 5-fold CV optimizing AUC, `lambda.1se`, seed `2026`). Feature prevalence filtering (`>= 5` carriers and `>= 5` non-carriers) is computed strictly on the training split to prevent data leakage.

| Antibiotic | Train / Test | Candidate Features | Genes Selected | Test AUC | Accuracy (@ 0.5) |
|---|---:|---:|---:|---:|---:|
| Ampicillin | 750 / 250 | 491 | 14 | **0.986** | 96.4% |
| Ceftriaxone | 494 / 165 | 483 | 4 | **0.980** | 94.5% |
| Gentamicin | 750 / 250 | 515 | 23 | **0.975** | 95.2% |
| Tetracycline | 433 / 144 | 500 | 4 | **0.927** | 92.4% |

## Requirements

- **R** 4.1 or newer (uses the native pipe `|>` and shorthand lambdas `\(x)`)
- **R packages** (installed automatically on first run if missing):
  - `tidyverse`
  - `httr2`
  - `glmnet`
  - `shiny`
  - `bslib`
  - `plotly`
  - `DT`

## Quick Start

1. Open `shii idk fam.Rproj` in RStudio (or set your working directory to the project folder).
2. Open `amr_Predictor.R` and click **Source** (or run `source("amr_Predictor.R")` in the R console).
3. All intermediate datasets (`amr_clean.rds`, `sampled_genome_antibiotic.csv`, `meta_sampled.rds`, `amr_genes.rds`) are cached, so the pipeline fits the models and launches the Shiny app in your browser in a few seconds.

### Configuration Flags (top of `amr_Predictor.R`)

| Flag | Default | Purpose |
|---|---|---|
| `REBUILD_ALL` | `FALSE` | Set to `TRUE` to ignore all cached `.rds`/`.csv` files and rebuild from raw inputs |
| `DOWNLOAD_GENES` | `TRUE` | Set to `FALSE` to skip API requests and load any already-cached batches |
| `GENE_TEST_RUN` | `FALSE` | Set to `TRUE` to test the BV-BRC API on 3 genomes only |
| `RUN_APP` | `TRUE` | Set to `FALSE` to run the pipeline and modelling steps without launching Shiny |

## Pipeline Overview (`amr_Predictor.R`)

1. **Step 1 — Clean AMR Phenotypes (`amr_clean.rds`):** Filters `PATRIC_genomes_AMR.txt` to *Escherichia coli* (excluding *Shigella*) and the four target antibiotics, collapses duplicate `(genome_id, antibiotic)` rows, flags conflicting phenotypes, and encodes `resistant` (`1`), `susceptible` (`0`), and intermediate/conflict (`NA`).
2. **Step 2 — Balanced Genome Sampling (`sampled_genome_antibiotic.csv`, `genome_list.txt`):** Samples up to 1,000 modelling-ready genomes per antibiotic (50/50 balanced where available), prioritizing genome reuse from smaller antibiotic sets to keep the unique genome count compact.
3. **Step 3 — Metadata Cleaning (`meta_sampled.rds`):** Subsets `genome_metadata` to the sampled genomes, extracts collection year, standardizes host groups (Human, Cattle, Poultry, Swine, Companion animal, etc.), removes non-country labels (e.g., `"Control"`), and corrects sign-flipped Western Hemisphere longitudes.
4. **Step 4 — AMR Gene Annotations (`amr_genes_batches_v2/`, `amr_genes.rds`):** Queries the BV-BRC `sp_gene` RQL API in batches of 25 genomes with automatic retries and per-batch caching; saves `amr_genes.rds` once all 60 batches succeed.
5. **Step 5 — Feature Matrix & LASSO Modelling:** Builds a binary genome × AMR gene/product presence/absence matrix (falling back to `product` when `gene` is blank), fits a cross-validated LASSO logistic model per antibiotic, and evaluates held-out AUC, ROC curve (with exact tie handling), accuracy, and selected gene log-odds coefficients.
6. **Step 6 — Shiny Visualizer:** Dark-themed interactive dashboard with six tabs:
   - **Overview:** Summary value boxes, stacked phenotype distribution by antibiotic, and resistant vs. susceptible donut chart
   - **Co-resistance:** Conditional co-resistance heatmap `P(resistant to col | resistant to row)` and top multi-drug resistance profiles
   - **Geography & hosts:** World choropleth map of resistance rate by country, resistance by host category, and collection-year trend
   - **Genes:** Resistant vs. susceptible gene prevalence dumbbell chart and searchable Fisher's exact test / odds ratio table (Benjamini–Hochberg adjusted)
   - **Model:** Held-out test AUC, accuracy at 0.5, ROC curve, LASSO log-odds coefficients, and predicted probability violin plots by true class
   - **Data:** Filterable tables for phenotypes, genome metadata, and AMR gene annotations

## Project Files

| File / Folder | Description |
|---|---|
| `amr_Predictor.R` | Main all-in-one pipeline, ML modelling, and Shiny app script |
| `shii idk fam.Rproj` | RStudio project file |
| `PATRIC_genomes_AMR.txt` | Raw BV-BRC AMR phenotype table (input) |
| `genome_metadata` | Raw BV-BRC genome metadata table (input) |
| `amr_clean.rds` | Cached cleaned *E. coli* phenotype table (Step 1) |
| `sampled_genome_antibiotic.csv` | Cached sampled genome × antibiotic table (Step 2) |
| `genome_list.txt` | Sorted unique sampled genome IDs (Step 2) |
| `meta_sampled.rds` | Cached metadata for sampled genomes (Step 3) |
| `amr_genes_batches_v2/` | Cached per-batch API responses (60 batches, Step 4) |
| `amr_genes.rds` | Complete combined AMR gene annotations for all 1,482 genomes (Step 4) |

> Earlier development files (`code 1.R`, `code 1b.R`, `code 2 not finished.R`, `amr_explorer.R`, `amr_genes_batches/`, `amr_genes_test.rds`) are superseded by `amr_Predictor.R`.

## Notes & Caveats

- Always read `genome_id` as **character** (not numeric) so IDs with trailing zeros (e.g., `"562.12960"`) are preserved.
- Because `PATRIC_genomes_AMR.txt` has no separate lab-vs-computational evidence column, all rows with valid `resistant`, `intermediate`, or `susceptible` labels are included during cleaning, while `intermediate` and `conflict` rows are excluded from binary ML training.
- If you set `REBUILD_ALL <- TRUE`, downloading all 60 gene batches from BV-BRC can take several minutes; finished batches are cached in `amr_genes_batches_v2/` so interrupted downloads resume automatically on re-run.
