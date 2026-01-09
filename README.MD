# Clone-aware bulk RNA-seq analysis of KRAS-G12C inhibitor resistance

This repository contains a workshop-style analysis pipeline for bulk RNA-seq
from a study of KRAS-G12C inhibitor (AMG510) response and resistance.

## Reference paper / dataset
- Paper: Science Advances (DOI: 10.1126/sciadv.adw9990)

## What this repo covers
- Global DESeq2 analysis with design: `~ Clone_pool + Status * Treatment`
- Four key contrasts: baseline, drug effect in naive, drug effect in resistant, interaction
- Clone-specific DESeq2 runs
- Meta-analysis across clones (Fisher + Stouffer Z + meta log2FC)
- Mixed-effects DE with limma-voom (clone as random/block effect)
- VariancePartition: fraction of expression variance due to clone/status/treatment
- Pre-ranked GSEA in Python (gseapy) across multiple gene set libraries

## Data availability
Raw count matrices from the original study are not redistributed here.
To reproduce results, obtain the dataset from the publication
and format it as described.

Dependencies:
- R >= 4.5
- Packages managed via `renv` (see `env/renv.lock`)
