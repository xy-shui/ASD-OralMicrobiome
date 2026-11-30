# ASD-OralMicrobiome

## Overview

This repository contains the source code and analysis scripts for the study **"Altered development of the oral microbiome in autism spectrum disorder"**. Using more than 12,000 salivary metagenomic samples from the SPARK cohort, this study characterizes age-dependent changes in the oral microbiome across the human lifespan and investigates alterations in these patterns in individuals with autism spectrum disorder (ASD). Our findings highlight oral microbiome development as an overlooked aspect of ASD-associated dysbiosis and provide insights into potential microbiome-based interventions.

## Key Components

The repository contains R scripts covering six main components of the study:

1. **Dynamics of the oral microbiome across the lifespan:** R scripts for analyzing and visualizing microbial taxonomic composition, alpha- and beta-diversity, and age-associated community variation.

2. **Altered oral microbiome development in ASD:** Scripts for comparing age-related microbial patterns between ASD and NT groups, visualizing differences in microbiota–age relationships.

3. **Delayed microbiome maturation associated with greater clinical severity:** Scripts for quantile regression-based classification of microbiome maturation status and visualization of its associations with developmental and clinical characteristics.

4. **Age-dependent oral microbial signatures in ASD:** Scripts for identifying microbial taxa associated with age, ASD status, and their interaction, evaluating their classification performance, and visualizing their age-dependent abundance patterns.

5. **Reorganized microbial ecological networks in ASD:** Scripts for microbial network construction, topological characterization, and age-stratified network comparisons.

6. **Functional shifts behind atypical oral microbiome development:** Scripts for characterizing species–pathway–enzyme relationships and linking functional alterations to their contributing microbial species.

## System and software requirements

The analyses were conducted using R (version 4.5.1), with Linux (CentOS Linux 7) used for part of the analyses.

**Required R packages:**

- vegan (v2.7.2)
- xgboost (v1.7.11.1)
- quantreg (v6.1)
- ranger (v0.17.0)
- pROC (v1.19.0.1)
- SpiecEasi (v1.1.3)
- igraph (v2.2.1)
- MaAsLin2 (v1.18.0)
- tidyverse (v2.0.0)
- data.table (v1.17.8)
- ggplot2 (v4.0.0)
- patchwork (v1.3.2)
- pheatmap (v1.0.13)
- openxlsx (v4.2.8.1)

**Software:**

- Samtools (v1.2.2)
- BBDuk (v37.62)
- MetaPhlAn (v4.0.6)
- HUMAnN (v3.8)
- PLINK 2
- Cytoscape (v3.9.1)

Additional R packages may be required depending on the individual script.

## Usage

Users can navigate to the corresponding directories and run individual scripts to reproduce the analyses or generate the corresponding figures. Before running a script, please ensure that the required R packages are installed and that the input files are available in the expected locations. File paths may need to be adjusted according to the local computing environment.

## Data

All raw genetic and phenotypic data for the SPARK cohort are available upon request from [SFARI Base](https://base.sfari.org/). The data used in this study are subject to the access policies and approval procedures of the SPARK program.

## Citation

Citation information will be updated upon publication.
