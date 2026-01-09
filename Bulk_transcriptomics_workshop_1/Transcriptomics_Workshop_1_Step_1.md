# Transcriptomics Workshop 1


- [Introduction](#introduction)
  - [Data source](#data-source)
    - [Research question](#research-question)
    - [Analysis workflow](#analysis-workflow)
  - [Setup](#setup)
- [Libraries and packages](#libraries-and-packages)
- [Loading Data](#loading-data)
- [Data Transformation](#data-transformation)
  - [Metadata](#metadata)
  - [Gene counts](#gene-counts)
- [Running DESEQ2:](#running-deseq2)
- [Results](#results)
  - [There are four contrasts, we are interested in
    exploring:](#there-are-four-contrasts-we-are-interested-in-exploring)
  - [Results tables](#results-tables)
    - [AMG510 vs vehicle in naïve
      cells](#amg510-vs-vehicle-in-naïve-cells)
    - [AMG510 vs vehicle in resistant
      cells](#amg510-vs-vehicle-in-resistant-cells)
    - [Resistant vs naïve at baseline (vehicle
      only)](#resistant-vs-naïve-at-baseline-vehicle-only)
    - [Interaction: difference in drug response (resistant vs
      naïve)](#interaction-difference-in-drug-response-resistant-vs-naïve)
  - [Visualizing the results](#visualizing-the-results)
    - [PCA](#pca)
    - [Adding the HGNC symbols](#adding-the-hgnc-symbols)
    - [Volcano plots](#volcano-plots)
      - [AMG510 vs vehicle in naïve
        cells](#amg510-vs-vehicle-in-naïve-cells-1)
      - [AMG510 vs vehicle in resistant
        cells](#amg510-vs-vehicle-in-resistant-cells-1)
      - [Resistant vs naïve at baseline (vehicle
        only)](#resistant-vs-naïve-at-baseline-vehicle-only-1)
      - [Interaction: difference in drug response (resistant vs
        naïve)](#interaction-difference-in-drug-response-resistant-vs-naïve-1)
      - [All contrasts](#all-contrasts)
    - [MA plots](#ma-plots)
      - [Baseline](#baseline)
      - [Interaction](#interaction)
    - [UpSet plots](#upset-plots)
  - [Interpretation of global
    results](#interpretation-of-global-results)
  - [Next](#next)
  - [References](#references)

# Introduction

RNA-Seq differential expression workshop with DESeq2. In this first step
of workshop 1, I will walk you through the steps of bulk transcriptomic
analysis. It will include setting up the packages required to be
installed in your environment, going through the files and transforming
them to be DESeq2 friendly. We will be running DESeq2 as a preliminary
analysis, visualizing the results with volcano plots, scatter plots, and
UpSet plots.

## Data source

The data source is a 2025 publication, titled: Oligo-CALL: A
next-generation barcoding platform for studying resistance to targeted
therapy. (Liu, Ban, and Gao 2025) The data is open-access and found on
GEO, here is the link:
<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE299095"
class="uri">//www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE299095</a>,

Based on this paper we can understand the purpose of this study, the
study design, and study results.

For this first workshop we would only be interested in the study design,
which we can visualize in Figure 1. Cancer tumors are made of many
different cell clones (subpopulations). When treated with a targeted
drug, like AMG510 a KRAS-G12C inhibitor, some clones die, but some are
already “pre-wired” to survive and eventually cause resistance. This
study has a total of 48 samples, it has 3 clones. It tested both pool
samples and clone specific samples. It tested Naïve and drug resistant
samples (Status). In this study AMG510 was given at 2 μM for a period of
3 weeks to lung cancer epithelial cell, from the NCI-H358 cell line. The
negative control samples were treated with the vehicle. Three biological
replicates were tested for each condition.

![Figure 1: Study design. This study has a total of 48 samples, it has 3
clones. It tested both pool samples and clone specific samples. It
tested Naïve and drug resistant samples (Status). In this study the drug
was AMG510, it was given at 2 μM for a period of 3 weeks to lung cancer
epithelial cell, from the NCI-H358 cell line. The negative control
samples were treated with the vehicle. Three biological replicates were
tested for each condition.](Study_design.png)

### Research question

Whether resistant and naïve cells respond differently to AMG510?

### Analysis workflow

In this workshop we will be following the analysis workflow shown in
Figure 2.

![Figure 2: Analysis
workflow](Bulk_transcriptomics_analysis_pipeline.png)

## Setup

This workshop is performed in Rstudio in a Quarto document. A Quarto
document allows us to code in both r and python with the correct
sourcing of python on ones system. For R and python to communicate, an r
package called “reticulate” must be installed. To ensure that you are
using the correct version of python you may force reticulate to use a
specific python before calling in the library itself.

``` r
reticulate::use_python("C:/ProgramData/miniconda3/python.exe", required = TRUE)
```

To check the version it will be using:

``` r
print(reticulate::py_config())
```

    python:         C:/ProgramData/miniconda3/python.exe
    libpython:      C:/ProgramData/miniconda3/python312.dll
    pythonhome:     C:/ProgramData/miniconda3
    version:        3.12.7 | packaged by conda-forge | (main, Oct  4 2024, 15:47:54) [MSC v.1941 64 bit (AMD64)]
    Architecture:   64bit
    numpy:          C:/ProgramData/miniconda3/Lib/site-packages/numpy
    numpy_version:  2.1.3

    NOTE: Python version was forced by use_python() function

# Libraries and packages

This workshop will be using several R libraries and python packages.
Table 1 shows the libraries required to be installed in your
environment.

| Name | Usage | R / Python | Cite |
|----|----|----|----|
| reticulate | Interface R with Python, allowing you to run Python code and use Python libraries directly from R. | R | Kalinowski et al. (2025) |
| tidyverse | A collection of R packages designed for data science, providing consistent tools for data manipulation, visualization, and analysis. | R | Wickham and RStudio (2023) |
| plyr | Provide tools for splitting data into pieces, applying functions to each piece, and combining the results back into a single object. | R | Wickham (2023) |
| kableExtra | Enhance and customize tables created with `knitr::kable()` for polished HTML output. | R | Zhu \[aut et al. (2024) |
| DESeq2 | Perform differential gene expression analysis on count-based RNA-seq data. | R | (Love, Huber, and Anders 2014; “DESeq2,” n.d.) |
| EnhancedVolcano | Create publication-ready volcano plots to visualize differential expression results. | R | “EnhancedVolcano” (n.d.) |
| UpSetR | Visualize complex set intersections as an alternative to Venn diagrams. | R | Conway, Lex, and Gehlenborg (2017) |
| biomaRt | Query biological databases (such as Ensembl) to retrieve gene annotations and genomic data. | R | “biomaRt” (n.d.) |
| enrichr | Perform gene set enrichment analysis by querying the Enrichr database to identify biological pathways, ontologies, and functional annotations associated with a gene list. | R | Jawaid (2025) |
| gridExtra | Arrange multiple plots or graphical objects into a single layout. | R | Auguie and Antonov (2017) |
| grid | Fine control over plot layout and graphical elements. | R | “Grid Package - RDocumentation” (n.d.) |
| ggpubr | Simplify the creation of publication-ready ggplot2-based figures with statistical annotations. | R | Kassambara (2025) |
| sys | Access system-level information such as command-line arguments, environment variables, and runtime settings. | Python | (**sys?**)–sy |
| pandas | Manipulate and analyze structured data using DataFrames, similar to spreadsheets or database tables. | Python | (**pandas?**)- |
| gseapy | Run Gene Set Enrichment Analysis (GSEA) and related enrichment methods in Python. | Python | (**gseapy?**): |

Table 1: Required libraries and packages

Loading the initial required libraries:

``` r
library("reticulate")
library(tidyverse)
library(plyr)
library(kableExtra)
library(DESeq2)
library(EnhancedVolcano)
library(UpSetR)
library(plotly)
library(biomaRt)
library(gridExtra)
library(grid)
library(ggpubr)
```

``` python
import sys
import pandas as pd
import gseapy as gp
from gseapy.plot import gseaplot
```

# Loading Data

Once the data from the link above is downloaded into the workshop’s
folder, it is good practice to place it in a Data folder. Let us load
the data and see its shape, we will name the data
“Original_gene_expression”.

``` r
Original_gene_expression <- read.csv("Data/GSE299096_RNAseq48.txt", sep = "\t", header = TRUE) 
dim(Original_gene_expression)
```

    [1]    48 22397

Data dimensions of 48 rows and 22,397 columns, meaning that the samples
are rows and that the genes are columns. Let us see the structure of the
data.

``` r
str(Original_gene_expression, list.len=10, vec.len=2)
```

    'data.frame':   48 obs. of  22397 variables:
     $ Sample.name    : chr  "AMG_102_130_C3_S9" "AMG_pool_A2_S47" ...
     $ Cell           : chr  "102" "Pool" ...
     $ Treatment      : chr  "Cont" "AMG" ...
     $ Resist         : chr  "Resis" "Resis" ...
     $ Samples        : chr  "102-Resist-Cont" "Pool-Resist-AMG" ...
     $ ENSG00000000003: num  779 765 ...
     $ ENSG00000000419: num  757 946 ...
     $ ENSG00000000457: num  241 288 ...
     $ ENSG00000000460: num  176 128 ...
     $ ENSG00000000971: num  530 280 ...
      [list output truncated]

The data structure tells us that the gene columns start on the 6th
column. Columns 1 to 5 are sample information, that we may call
metadata. This also tells us that the gene columns are considered
numbers, and that the metadata columns are considered characters.

# Data Transformation

## Metadata

DESeq2 prefers the gene counts and the metadata to be separate. We need
to format the metadata, and transform the columns into their correct
data types.

``` r
Metadata <- Original_gene_expression[ , c(1:5)]
head(Metadata) 
```

             Sample.name Cell Treatment Resist         Samples
    1  AMG_102_130_C3_S9  102      Cont  Resis 102-Resist-Cont
    2    AMG_pool_A2_S47 Pool       AMG  Resis Pool-Resist-AMG
    3  Cont_pool__C3_S39 Pool      Cont Naivee Pool-Naive-Cont
    4  Cont_pool__A1_S40 Pool       AMG Naivee  Pool-Naive-AMG
    5 AMG_103_117_A3_S24  103       AMG  Resis  103-Resist-AMG
    6 Cont_102_130_A3_S6  102       AMG Naivee   102-Naive-AMG

``` r
Metadata$Cell <- as.factor(Metadata$Cell)
Metadata$Treatment <- as.factor(Metadata$Treatment)
Metadata$Resist <- as.factor(Metadata$Resist)
Metadata$Samples <- as.factor(Metadata$Samples)
str(Metadata)
```

    'data.frame':   48 obs. of  5 variables:
     $ Sample.name: chr  "AMG_102_130_C3_S9" "AMG_pool_A2_S47" "Cont_pool__C3_S39" "Cont_pool__A1_S40" ...
     $ Cell       : Factor w/ 4 levels "102","103","106",..: 1 4 4 4 2 1 4 2 3 1 ...
     $ Treatment  : Factor w/ 2 levels "AMG","Cont": 2 1 2 1 1 1 2 2 1 2 ...
     $ Resist     : Factor w/ 2 levels "Naivee","Resis": 2 2 1 1 2 1 1 1 1 1 ...
     $ Samples    : Factor w/ 16 levels "102-Naive-AMG",..: 4 15 14 13 7 1 14 6 9 2 ...

Renaming the columns and the factor levels. DESeq2 likes the Sample_ID
as an index column.

``` r
colnames(Metadata)[colnames(Metadata) == 'Sample.name'] <- 'Sample_ID'
colnames(Metadata)[colnames(Metadata) == 'Cell'] <- 'Clone_pool'
Metadata$Clone_pool <- revalue(Metadata$Clone_pool, c("102" = "1", "103" = "2", "106" = "3", "Pool" = "Pool"))
colnames(Metadata)[colnames(Metadata) == 'Resist'] <- 'Status'
Metadata$Status <- revalue(Metadata$Status, c("Naivee" = "Naive", "Resis" = "Resistant"))
Metadata$Treatment <- revalue(Metadata$Treatment, c("AMG" = "AMG510", "Cont" = "Vehicle"))
Metadata$Treatment <- relevel(Metadata$Treatment, ref = "Vehicle")
colnames(Metadata)[colnames(Metadata) == 'Samples'] <- 'Group'
rownames(Metadata) = Metadata$Sample_ID
Metadata = Metadata[, -c(1)]
head(Metadata)
```

                       Clone_pool Treatment    Status           Group
    AMG_102_130_C3_S9           1   Vehicle Resistant 102-Resist-Cont
    AMG_pool_A2_S47          Pool    AMG510 Resistant Pool-Resist-AMG
    Cont_pool__C3_S39        Pool   Vehicle     Naive Pool-Naive-Cont
    Cont_pool__A1_S40        Pool    AMG510     Naive  Pool-Naive-AMG
    AMG_103_117_A3_S24          2    AMG510 Resistant  103-Resist-AMG
    Cont_102_130_A3_S6          1    AMG510     Naive   102-Naive-AMG

## Gene counts

Removing the metadata from the gene counts, renaming the ID column, and
transposing the data. DESeq2 likes the Gene.ID as an index column.

``` r
counts = Original_gene_expression[, -c(2, 3, 4, 5)]
names(counts)[names(counts) == 'Sample.name'] <- 'Gene.ID'
counts = as.data.frame(t(counts))
colnames(counts) <- counts$Gene.ID
names(counts) <- lapply(counts[1, ], as.character)
counts <- counts[-1,] 
str(counts, list.len=5, vec.len=2)
```

    'data.frame':   22392 obs. of  48 variables:
     $ AMG_102_130_C3_S9  : chr  " 778.5838" " 757.0874" ...
     $ AMG_pool_A2_S47    : chr  " 764.7706" " 945.5869" ...
     $ Cont_pool__C3_S39  : chr  " 943.6949" " 822.1673" ...
     $ Cont_pool__A1_S40  : chr  " 792.4314" " 683.4027" ...
     $ AMG_103_117_A3_S24 : chr  " 711.8383" " 715.3798" ...
      [list output truncated]

Checking if the order of the counts matches the order of the metadata:

``` r
all(colnames(counts) == rownames(Metadata))
```

    [1] TRUE

Transforming the gene counts from characters to numeric. DESeq2 accepts
the gene counts only if they are whole numbers, so we round them.

``` r
counts_mat <- as.matrix(counts)
storage.mode(counts_mat) <- "numeric"
counts_mat <- round(counts_mat)
```

# Running DESEQ2:

Here the chosen design is adjusting for the clone and status while
measuring the interaction and correlation with the treatment, we will
consider this model a global model.

``` r
dds <- DESeqDataSetFromMatrix(
  countData = counts_mat,
  colData   = Metadata,
  design    = ~ Clone_pool + Status * Treatment
)
```

    converting counts to integer mode

``` r
dds <- DESeq(dds)
```

    estimating size factors

    estimating dispersions

    gene-wise dispersion estimates

    mean-dispersion relationship

    final dispersion estimates

    fitting model and testing

``` r
dds
```

    class: DESeqDataSet 
    dim: 22392 48 
    metadata(1): version
    assays(4): counts mu H cooks
    rownames(22392): ENSG00000000003 ENSG00000000419 ... ENSG00000293550
      ENSG00000293552
    rowData names(42): baseMean baseVar ... deviance maxCooks
    colnames(48): AMG_102_130_C3_S9 AMG_pool_A2_S47 ... Cont_pool__A3_S42
      Cont_106_125_C1_S25
    colData names(5): Clone_pool Treatment Status Group sizeFactor

Checking the names of the results comparisons

``` r
resultsNames(dds)
```

    [1] "Intercept"                       "Clone_pool_2_vs_1"              
    [3] "Clone_pool_3_vs_1"               "Clone_pool_Pool_vs_1"           
    [5] "Status_Resistant_vs_Naive"       "Treatment_AMG510_vs_Vehicle"    
    [7] "StatusResistant.TreatmentAMG510"

# Results

#### There are four contrasts, we are interested in exploring:

1.  **AMG510 vs vehicle in naïve cells**

    *Treatment_AMG510_vs_Vehicle*

    Drug effect in naïve cells, this is the main treatment coefficient:
    log2FC(AMG510 vs vehicle) in naïve cells, accounting for clone.

2.  **AMG510 vs vehicle in resistant cells**

    Drug effect in resistant cells calculated as the sum of the drug
    effect in naive and the interaction. Drug effect in naïve
    *\[Treatment_AMG510_vs_Vehicle\]* + interaction term
    *\[Statusresistant.TreatmentAMG510\]*.

    log2FC(AMG in resistant vs vehicle in resistant) = log2FC(AMG vs
    vehicle in naïve) + interaction.

3.  **Resistant vs naïve at baseline (vehicle only)**

    *Status_Resistant_vs_Naive*

    This is the status main effect: what’s different between resistant
    and naïve in vehicle-treated cells.

4.  **Interaction: difference in drug response (resistant vs naïve)**

    *StatusResistant.TreatmentAMG510*

    This asks: Does AMG510 change expression differently in resistant
    cells compared to naïve?

    Large \|log2FC\| here = genes whose drug response is altered by
    resistance

## Results tables

### AMG510 vs vehicle in naïve cells

With the “results” function we can view the results of a contrast. Let
us view and sort the results based on their adjusted p-value. DESeq2
stores gene IDs as row names, not as a column, so we should turn them
back into a column.

``` r
res_global_drug_naive <- results(dds, 
                          name = "Treatment_AMG510_vs_Vehicle") %>%
  as.data.frame() %>%
  rownames_to_column("GENE.ID")
res_global_drug_naive_ord <- res_global_drug_naive[order(res_global_drug_naive$padj), ]
head(res_global_drug_naive_ord, 10) 
```

                  GENE.ID  baseMean log2FoldChange      lfcSE      stat
    483   ENSG00000038427 1125.3128      -3.816432 0.12946386 -29.47875
    13802 ENSG00000198853 1987.3365       1.595610 0.06064461  26.31083
    6876  ENSG00000141574  264.0850       4.083929 0.15575808  26.21970
    9529  ENSG00000164951 1205.7693      -2.264845 0.08759340 -25.85634
    12900 ENSG00000187720  935.6311      -2.510530 0.10031244 -25.02710
    6055  ENSG00000135924  484.9978       1.340697 0.05659313  23.69009
    7392  ENSG00000145819  681.3768      -2.730918 0.11790784 -23.16146
    6896  ENSG00000141738  282.7963       1.555889 0.06798509  22.88573
    1865  ENSG00000099860 1056.8953       1.387370 0.06086548  22.79404
    11944 ENSG00000180914  643.0338       3.133099 0.14230631  22.01658
                 pvalue          padj
    483   5.391879e-191 1.206541e-186
    13802 1.441769e-152 1.613123e-148
    6876  1.584691e-151 1.182021e-147
    9529  2.064879e-147 1.155145e-143
    12900 3.100204e-138 1.387465e-134
    6055  4.561742e-124 1.701302e-120
    7392  1.114305e-118 3.562115e-115
    6896  6.444954e-116 1.802734e-112
    1865  5.254121e-115 1.306350e-111
    11944 1.997706e-107 4.470267e-104

The paper marked significance when the adjusted p-value is \< 0.01 and
when the fold change is \> 2. This keeps the statistically significant
strongly **upregulated** (\> +2) and **downregulated** (\< -2) genes.

``` r
res_global_drug_naive_sig <- as.data.frame(res_global_drug_naive_ord) %>%
  filter(
    !is.na(padj),
    padj < 0.01,
    abs(log2FoldChange) > 2
  )
nrow(res_global_drug_naive_sig)
```

    [1] 699

This means that we have **699** genes that are found to be significantly
deferentially expressed in AMG510 vs vehicle in naïve cells.

Let us save the results table in a csv file, in a results folder.

``` r
write.csv(as.data.frame(res_global_drug_naive_ord), file="Results/res_global_drug_naive_ord.csv")
```

### AMG510 vs vehicle in resistant cells

``` r
res_global_drug_resistant <- results(
  dds,
  contrast = list(
    c("Treatment_AMG510_vs_Vehicle",
      "StatusResistant.TreatmentAMG510")
  )
) %>%
  as.data.frame() %>%
  rownames_to_column("GENE.ID")
res_global_drug_resistant_ord <- res_global_drug_resistant[order(res_global_drug_resistant$padj), ]
head(res_global_drug_resistant_ord, 10)
```

                  GENE.ID  baseMean log2FoldChange      lfcSE      stat
    483   ENSG00000038427 1125.3128      -3.761533 0.13034916 -28.85736
    10532 ENSG00000170425  259.1237      -2.574998 0.09940872 -25.90314
    7392  ENSG00000145819  681.3768      -3.050473 0.11815147 -25.81832
    12894 ENSG00000187678  537.4280      -5.281645 0.20885559 -25.28850
    11288 ENSG00000175592 1382.8775      -3.624443 0.14737066 -24.59406
    11317 ENSG00000175832  272.5062      -5.695589 0.24245790 -23.49104
    6876  ENSG00000141574  264.0850       3.696578 0.15890715  23.26250
    8884  ENSG00000161714 4519.1587       1.442517 0.06279780  22.97082
    12900 ENSG00000187720  935.6311      -2.283706 0.09997386 -22.84304
    122   ENSG00000006468  215.1211      -4.201560 0.18689291 -22.48111
                 pvalue          padj
    483   4.095806e-183 9.165185e-179
    10532 6.138967e-148 6.868584e-144
    7392  5.522362e-147 4.119130e-143
    12894 4.274450e-141 2.391234e-137
    11288 1.462170e-133 6.543795e-130
    11317 5.036122e-122 1.878222e-118
    6876  1.063117e-119 3.398482e-116
    8884  9.126599e-117 2.552824e-113
    12900 1.713949e-115 4.261449e-112
    122   6.353000e-112 1.421611e-108

``` r
res_global_drug_resistant_sig <- as.data.frame(res_global_drug_resistant_ord) %>%
  filter(
    !is.na(padj),
    padj < 0.01,
    abs(log2FoldChange) > 2
  )
nrow(res_global_drug_resistant_sig)
```

    [1] 741

This means that **741** genes are found to be significantly
deferentially expressed in AMG510 vs vehicle in resistant cells.

``` r
write.csv(as.data.frame(res_global_drug_resistant_ord), file="Results/res_global_drug_resistant_ord.csv")
```

### Resistant vs naïve at baseline (vehicle only)

``` r
res_global_baseline <- results(dds, name = "Status_Resistant_vs_Naive") %>%
  as.data.frame() %>%
  rownames_to_column("GENE.ID")
res_global_baseline_ord <- res_global_baseline[order(res_global_baseline$padj), ]
head(res_global_baseline_ord, 10)
```

                  GENE.ID   baseMean log2FoldChange      lfcSE      stat
    12635 ENSG00000185686  622.17017      2.0071763 0.14423265  13.91624
    7078  ENSG00000143393 1762.30038     -0.4290067 0.03108890 -13.79936
    9997  ENSG00000167528   64.16687      2.1902302 0.16406556  13.34972
    12756 ENSG00000186472  481.86818      1.0595417 0.08735672  12.12891
    6410  ENSG00000138069 2150.99378     -0.3415034 0.02920790 -11.69216
    12668 ENSG00000185885  474.64412     -2.0664576 0.18334846 -11.27066
    14730 ENSG00000214944  840.69211      0.5390821 0.04945303  10.90089
    1445  ENSG00000084636  177.85248     -0.9663884 0.08900734 -10.85740
    11482 ENSG00000177150  603.82324      0.7408174 0.06873184  10.77837
    7118  ENSG00000143569 4941.52644     -0.3875015 0.03677745 -10.53639
                pvalue         padj
    12635 5.047612e-44 1.129504e-39
    7078  2.571429e-43 2.877044e-39
    9997  1.188871e-40 8.867792e-37
    12756 7.423221e-34 4.152735e-30
    6410  1.397883e-31 6.256088e-28
    12668 1.831980e-29 6.832368e-26
    14730 1.141336e-27 3.648524e-24
    1445  1.839101e-27 5.144194e-24
    11482 4.355214e-27 1.082851e-23
    7118  5.871074e-26 1.313770e-22

``` r
res_global_baseline_sig <- as.data.frame(res_global_baseline_ord) %>%
  filter(
    !is.na(padj),
    padj < 0.01,
    abs(log2FoldChange) > 2
  )
nrow(res_global_baseline_sig)
```

    [1] 131

This means that **131** genes have a different expression between naïve
cells and resistant cells that are treated with only the vehicle.

``` r
write.csv(as.data.frame(res_global_baseline_ord), file="Results/res_global_baseline_ord.csv")
```

### Interaction: difference in drug response (resistant vs naïve)

``` r
res_global_interaction <- results(dds, 
                           name = "StatusResistant.TreatmentAMG510") %>%
  as.data.frame() %>%
  rownames_to_column("GENE.ID")
res_global_interaction_ord <- res_global_interaction[order(res_global_interaction$padj), ]
head(res_global_interaction_ord, 10)
```

                  GENE.ID   baseMean log2FoldChange      lfcSE      stat
    7525  ENSG00000147130 1443.24979      0.3547372 0.04110236  8.630582
    13455 ENSG00000197410  172.67662      0.9804294 0.12661698  7.743269
    10446 ENSG00000169908  672.30397     -1.5398136 0.21548118 -7.145931
    642   ENSG00000054654  475.17886      0.6422669 0.09046929  7.099281
    6455  ENSG00000138356   26.08184     -2.5051067 0.35551127 -7.046490
    1769  ENSG00000094916 4247.62104      0.4203115 0.06132594  6.853731
    2385  ENSG00000103056   27.41845     -2.8185096 0.41109707 -6.856068
    9489  ENSG00000164761   39.33412     -1.7103369 0.26500964 -6.453867
    18991 ENSG00000260328   37.67667     -1.9788004 0.30602453 -6.466150
    6734  ENSG00000140465   45.59034     -2.4283471 0.38619920 -6.287810
                pvalue         padj
    7525  6.104075e-18 1.075172e-13
    13455 9.689287e-15 8.533355e-11
    10446 8.938812e-13 5.248274e-09
    642   1.254079e-12 5.522336e-09
    6455  1.834871e-12 6.463883e-09
    1769  7.194847e-12 1.810429e-08
    2385  7.078147e-12 1.810429e-08
    9489  1.090317e-10 2.133872e-07
    18991 1.005314e-10 2.133872e-07
    6734  3.219760e-10 5.671285e-07

``` r
res_global_interaction_sig <- as.data.frame(res_global_interaction_ord) %>%
  filter(
    !is.na(padj),
    padj < 0.01,
    abs(log2FoldChange) > 2
  )
nrow(res_global_interaction_sig)
```

    [1] 21

This means that **21** genes have strongly altered drug response due to
resistance.

``` r
write.csv(as.data.frame(res_global_interaction_ord), file="Results/res_global_interaction_ord.csv")
```

## Visualizing the results

### PCA

Principle component analysis (PCA) will help us run a fast sanity check
that our study design and data are behaving as expected. We need to
ensure that the dataset is structured, the replicates are behaving, and
that the main factors are separating the samples. We apply
variance-stabilizing transformation (VST) before PCA because PCA is
based on euclidean distances and covariance structure. These assume:
roughly homoscedastic data (similar variance across features). Raw
RNA-seq counts have very high variance at low counts and mean–variance
dependence. So, we will use vst to transform the raw counts so that the
variance is approximately constant across expression levels and the
distances between samples become meaningful.

VST

``` r
vsd <- vst(dds)
```

Let us plot the PCA with the 1st and 2nd components

``` r
PCA_1_2 <- plotPCA(vsd, intgroup=c("Clone_pool","Status", "Treatment"), pcsToUse = c(1, 2))
```

    using ntop=500 top features by variance

``` r
PCA_1_2 <- PCA_1_2 +
  aes(
    text = paste(
      "Clone:", Clone_pool,
      "<br>Status:", Status,
      "<br>Treatment:", Treatment
    )
  )
PCA_1_2 <- PCA_1_2  +
  theme_minimal(base_size = 12) +
  labs(
    title = "PCA: PC1 vs PC2",
    subtitle = "After VST", 
    colour="Group"
  )
#PCA_1_2 <- ggplotly(PCA_1_2, tooltip = "text")
PCA_1_2
```

![](Transcriptomics_Workshop_1_Step_1_files/figure-commonmark/PCA_1_2-1.png)

We can see that replicates are behaving well. We can also identify that
the main driver of principle component 1 (PC1) is the treatment, as we
observe a clear separation between the vehicle treated samples on the
left and the AMG510 treated samples on the right. This also means that
41% of variance in the results is atributed to the treatment. Moreover,
PC2 with 23% variance is dividing clone 1 & 2 on top and clone 3 on the
bottom, while the pool samples are further away from each gathering.

We can also check the 1st and 3rd components

``` r
PCA_1_3 <- plotPCA(vsd, intgroup=c("Clone_pool","Status", "Treatment"), pcsToUse = c(1, 3))
```

    using ntop=500 top features by variance

``` r
PCA_1_3 <- PCA_1_3 +
  aes(
    text = paste(
      "Clone:", Clone_pool,
      "<br>Status:", Status,
      "<br>Treatment:", Treatment
    )
  )
PCA_1_3 <- PCA_1_3  +
  theme_minimal(base_size = 12) +
  labs(
    title = "PCA: PC1 vs PC3",
    subtitle = "After VST", 
    colour="Group"
  )
#PCA_1_3 <- ggplotly(PCA_1_3, tooltip = "text")
PCA_1_3
```

![](Transcriptomics_Workshop_1_Step_1_files/figure-commonmark/PCA_1_3-1.png)

### Adding the HGNC symbols

The HGNC symbols are more informative than the ensemble gene ids that we
currently have. To create more informative visualizations we should use
them instead. The biomart library helps us to get these symbols.

``` r
ensembl <- useEnsembl(biomart="genes")
datasets = listDatasets(ensembl)
dataset_nb = grep("human", datasets$description, ignore.case=TRUE)
dataset = datasets$dataset[dataset_nb]
dataset
```

    [1] "hsapiens_gene_ensembl"

``` r
ensembl <- useDataset(dataset=dataset, mart=ensembl)
```

``` r
attributes <- c("ensembl_gene_id","hgnc_symbol")
values <- list(ensembl_gene_id=c())
all.genes <- getBM(attributes=attributes, values=values, mart=ensembl)
colnames(all.genes)[1] = "GENE.ID"
head(all.genes)
```

              GENE.ID hgnc_symbol
    1 ENSG00000210049       MT-TF
    2 ENSG00000211459     MT-RNR1
    3 ENSG00000210077       MT-TV
    4 ENSG00000210082     MT-RNR2
    5 ENSG00000209082      MT-TL1
    6 ENSG00000198888      MT-ND1

Having this Ensembl gene ID to HGNC symbol dictionary we can now add the
HGNC symbol as a new column to our results tables, with a suffix of
\_md: merged data. Let us see the interaction table.

``` r
res_global_drug_naive_md <- merge(all.genes, res_global_drug_naive_ord, by="GENE.ID")
res_global_drug_resistant_md <- merge(all.genes, res_global_drug_resistant_ord, by="GENE.ID")
res_global_baseline_md <- merge(all.genes, res_global_baseline_ord, by="GENE.ID")
res_global_interaction_md <- merge(all.genes, res_global_interaction_ord, by="GENE.ID")
head(res_global_interaction_md)
```

              GENE.ID hgnc_symbol baseMean log2FoldChange      lfcSE       stat
    1 ENSG00000000003      TSPAN6 820.7133     0.15931507 0.08179307  1.9477819
    2 ENSG00000000419        DPM1 790.1624    -0.24225974 0.12168806 -1.9908260
    3 ENSG00000000457       SCYL3 284.2680     0.14192549 0.08175838  1.7359138
    4 ENSG00000000460       FIRRM 126.9672     0.05281075 0.20705770  0.2550533
    5 ENSG00000000971         CFH 701.6354     0.46588257 0.32085236  1.4520154
    6 ENSG00000001036       FUCA2 719.0923    -0.13433001 0.10613778 -1.2656192
          pvalue      padj
    1 0.05144107 0.2921906
    2 0.04650002 0.2752417
    3 0.08257908 0.3688002
    4 0.79868193 0.9379959
    5 0.14649732 0.4822252
    6 0.20564945 0.5622085

Note here that this results table is not ordered by the adjusted p-value
but by the Ensembl gene IDs.

### Volcano plots

EnhancedVolcano package helps us visualize or result tables, it takes
into account the significance through the color keys.

#### AMG510 vs vehicle in naïve cells

``` r
Color_key <- 
 ifelse(res_global_drug_naive_md$log2FoldChange < -2, "lightblue", ifelse(res_global_drug_naive_md$log2FoldChange > 2, "red", "lightgrey"))
Color_key[is.na(Color_key)] <- "lightgrey"
names(Color_key)[Color_key == "lightgrey"] <- "Non Significant"
names(Color_key)[Color_key == "lightblue"] <- "Downregulated"
names(Color_key)[Color_key == "red"] <- "Upregulated"
res_global_drug_naive_volcano <- EnhancedVolcano(res_global_drug_naive_md, lab = res_global_drug_naive_md$hgnc_symbol, title = "AMG510 vs vehicle in naïve cells", subtitle = NULL, x='log2FoldChange', y='padj', pCutoff = 0.01,FCcutoff = 2, colCustom = Color_key, labSize = 3.0, legendPosition = 'null', caption = NULL, axisLabSize = 12, titleLabSize = 14,legendLabSize = 10)
res_global_drug_naive_volcano
```

![](Transcriptomics_Workshop_1_Step_1_files/figure-commonmark/res_global_drug_naive_volcano-1.png)

#### AMG510 vs vehicle in resistant cells

``` r
Color_key <- 
 ifelse(res_global_drug_resistant_md$log2FoldChange < -2, "lightblue", ifelse(res_global_drug_resistant_md$log2FoldChange > 2, "red", "lightgrey"))
Color_key[is.na(Color_key)] <- "lightgrey"
names(Color_key)[Color_key == "lightgrey"] <- "Non Significant"
names(Color_key)[Color_key == "lightblue"] <- "Downregulated"
names(Color_key)[Color_key == "red"] <- "Upregulated"
res_global_drug_resistant_volcano <- EnhancedVolcano(res_global_drug_resistant_md, lab = res_global_drug_resistant_md$hgnc_symbol, title = "AMG510 vs vehicle in resistant cells", subtitle = NULL, x='log2FoldChange', y='padj', pCutoff = 0.01,FCcutoff = 2, colCustom = Color_key, labSize = 3.0, legendPosition = 'null', caption = NULL, axisLabSize = 12, titleLabSize = 14,legendLabSize = 10)
res_global_drug_resistant_volcano
```

![](Transcriptomics_Workshop_1_Step_1_files/figure-commonmark/res_global_drug_resistant_volcano-1.png)

#### Resistant vs naïve at baseline (vehicle only)

``` r
Color_key <- 
 ifelse(res_global_baseline_md$log2FoldChange < -2, "lightblue", ifelse(res_global_baseline_md$log2FoldChange > 2, "red", "lightgrey"))
Color_key[is.na(Color_key)] <- "lightgrey"
names(Color_key)[Color_key == "lightgrey"] <- "Non Significant"
names(Color_key)[Color_key == "lightblue"] <- "Downregulated"
names(Color_key)[Color_key == "red"] <- "Upregulated"
res_global_baseline_volcano <- EnhancedVolcano(res_global_baseline_md, lab = res_global_baseline_md$hgnc_symbol, title = "Resistant vs naïve at baseline (vehicle only)", subtitle = NULL, x='log2FoldChange', y='padj', pCutoff = 0.01,FCcutoff = 2, colCustom = Color_key, labSize = 3.0, legendPosition = 'null', caption = NULL, axisLabSize = 12, titleLabSize = 14,legendLabSize = 10)
res_global_baseline_volcano
```

![](Transcriptomics_Workshop_1_Step_1_files/figure-commonmark/res_global_baseline_volcano-1.png)

#### Interaction: difference in drug response (resistant vs naïve)

``` r
Color_key <- 
 ifelse(res_global_interaction_md$log2FoldChange < -2, "lightblue", ifelse(res_global_interaction_md$log2FoldChange > 2, "red", "lightgrey"))
Color_key[is.na(Color_key)] <- "lightgrey"
names(Color_key)[Color_key == "lightgrey"] <- "Non Significant"
names(Color_key)[Color_key == "lightblue"] <- "Downregulated"
names(Color_key)[Color_key == "red"] <- "Upregulated"
res_global_interaction_volcano <- EnhancedVolcano(res_global_interaction_md, lab = res_global_interaction_md$hgnc_symbol, title = "Interaction: 𝚫 drug response (resistant vs naïve)", subtitle = NULL, x='log2FoldChange', y='padj', pCutoff = 0.01,FCcutoff = 2, ylim = c(0, -log10(10e-15)),xlim=c(-4, 4), colCustom = Color_key, labSize = 3.0, legendPosition = 'null', caption = NULL, axisLabSize = 12, titleLabSize = 14,legendLabSize = 10)
res_global_interaction_volcano
```

![](Transcriptomics_Workshop_1_Step_1_files/figure-commonmark/res_global_interaction_volcano-1.png)

#### All contrasts

We can place all the volcano plots in one figure.

``` r
Global_volcano <- grid.arrange(res_global_drug_naive_volcano, res_global_drug_resistant_volcano, res_global_baseline_volcano, res_global_interaction_volcano, ncol=2, nrow = 2, top = textGrob('Global contrasts', just = c('center'), gp = gpar(fontsize = 20)))
```

![](Transcriptomics_Workshop_1_Step_1_files/figure-commonmark/Global_volcano-1.png)

### MA plots

Another plot we would be interested to visualize is the MA plot, as it
checks the global expression shifts and how the effect size is compared
to the abundance. On the y-axis we have M (log fold change) and A (mean
expression) is on the x-axis. Each dot is a gene; the x-axis shows how
strongly it is expressed, and the y-axis shows how much it changes
between conditions. Significant genes deviating from zero indicate
biologically meaningful differences.

We should always use shrunken log2FC when plotting the MA plots.

#### Baseline

``` r
res_global_baseline_shrink <- lfcShrink(
  dds,
  coef = "Status_Resistant_vs_Naive",
  type = "apeglm"
)
```

    using 'apeglm' for LFC shrinkage. If used in published research, please cite:
        Zhu, A., Ibrahim, J.G., Love, M.I. (2018) Heavy-tailed prior distributions for
        sequence count data: removing the noise and preserving large differences.
        Bioinformatics. https://doi.org/10.1093/bioinformatics/bty895

``` r
res_global_baseline_shrink_df <- as.data.frame(res_global_baseline_shrink)

res_global_baseline_shrink_df$gene <- rownames(res_global_baseline_shrink_df)

res_global_baseline_shrink_df <- res_global_baseline_shrink_df |>
  dplyr::filter(!is.na(baseMean), !is.na(log2FoldChange))
res_global_baseline_shrink_df$highlight <- with(
  res_global_baseline_shrink_df,
  padj < 0.01 & abs(log2FoldChange) > 2
)
dim(res_global_baseline_shrink_df)
```

    [1] 22392     7

``` r
ggplot(res_global_baseline_shrink_df, aes(x = baseMean, y = log2FoldChange)) +
  geom_point(
    aes(colour=highlight),
    alpha = 0.6,
    size = 0.6
  ) +
  scale_x_log10() +
  scale_colour_manual(name="Significance", values=c("TRUE"="red", "FALSE" = "grey"), na.value="grey50")+
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.6) +
  coord_cartesian(ylim = c(-5, 5)) +
  theme_minimal(base_size = 12) +
  labs(
    title = "Baseline resistance (global model)",
    subtitle = "|log2FC| from shrunken DESeq2 estimates",
    x = "Mean normalized expression (log scale)",
    y = "Log2 fold change"
  )
```

![](Transcriptomics_Workshop_1_Step_1_files/figure-commonmark/res_global_baseline_shrink_MA-1.png)

``` r
library(scales)
library(viridis)
ma_g_b2 <- ggplot(res_global_baseline_shrink_df, aes(baseMean, log2FoldChange, colour=padj)) + geom_point(size=1) + scale_y_continuous(oob=squish) + scale_x_log10() + geom_hline(yintercept = 0, colour="darkorchid4", size=1, linetype="longdash") + labs(x="Mean of normalized counts", y="Log Fold Change") + scale_colour_viridis(direction=-1, trans='sqrt') + theme_minimal() + geom_density_2d(colour="black", size=0.51) +
  labs(
    title = "Baseline resistance (global model)",
    subtitle = "|log2FC| from shrunken DESeq2 estimates",
    x = "Mean normalized expression (log scale)",
    y = "Log2 fold change"
  )
ma_g_b2
```

![](Transcriptomics_Workshop_1_Step_1_files/figure-commonmark/res_global_baseline_shrink_MA2-1.png)

#### Interaction

``` r
res_global_interaction_shrink <- lfcShrink(
  dds,
  coef = "StatusResistant.TreatmentAMG510",
  type = "apeglm"
)
```

    using 'apeglm' for LFC shrinkage. If used in published research, please cite:
        Zhu, A., Ibrahim, J.G., Love, M.I. (2018) Heavy-tailed prior distributions for
        sequence count data: removing the noise and preserving large differences.
        Bioinformatics. https://doi.org/10.1093/bioinformatics/bty895

``` r
res_global_interaction_shrink_df <- as.data.frame(res_global_interaction_shrink)

res_global_interaction_shrink_df$gene <- rownames(res_global_interaction_shrink_df)

res_global_interaction_shrink_df <- res_global_interaction_shrink_df |>
  dplyr::filter(!is.na(baseMean), !is.na(log2FoldChange))
res_global_interaction_shrink_df$highlight <- with(
  res_global_interaction_shrink_df,
  padj < 0.01 & abs(log2FoldChange) > 2
)
dim(res_global_interaction_shrink_df)
```

    [1] 22392     7

``` r
ggplot(res_global_interaction_shrink_df, aes(x = baseMean, y = log2FoldChange)) +
  geom_point(
    aes(colour=highlight),
    alpha = 0.6,
    size = 0.6
  ) +
  scale_x_log10() +
  scale_colour_manual(name="Significance", values=c("TRUE"="red", "FALSE" = "grey"), na.value="grey50")+
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.6) +
  coord_cartesian(ylim = c(-5, 5)) +
  theme_minimal(base_size = 12) +
  labs(
    title = "Interaction (global model)",
    subtitle = "|log2FC| from shrunken DESeq2 estimates",
    x = "Mean normalized expression (log scale)",
    y = "Log2 fold change"
  )
```

![](Transcriptomics_Workshop_1_Step_1_files/figure-commonmark/res_global_interaction_shrink_MA-1.png)

``` r
library(scales)
library(viridis)
ma_g_I2 <- ggplot(res_global_interaction_shrink_df, aes(baseMean, log2FoldChange, colour=padj)) + geom_point(size=1) + scale_y_continuous(oob=squish) + scale_x_log10() + geom_hline(yintercept = 0, colour="darkorchid4", size=1, linetype="longdash") + labs(x="Mean of normalized counts", y="Log Fold Change") + scale_colour_viridis(direction=-1, trans='sqrt') + theme_minimal() + geom_density_2d(colour="black", size=0.51) +
  labs(
    title = "Interaction (global model)",
    subtitle = "|log2FC| from shrunken DESeq2 estimates",
    x = "Mean normalized expression (log scale)",
    y = "Log2 fold change"
  )
ma_g_I2
```

![](Transcriptomics_Workshop_1_Step_1_files/figure-commonmark/res_global_interaction_shrink_MA2-1.png)

### UpSet plots

Similar to venn diagrams, we will be able to identify which significant
genes are shared between the different contrasts. We need to identify
the shared, and the unique genes per contrast, then we can visualize
them. First, we need to identify the significant genes per contrast,
through the function “get_sig_genes”.

``` r
get_sig_genes <- function(res, gene_col = "GENE.ID",
                          padj_cutoff = 0.01, log2fc_cutoff = 2) {
  res <- as.data.frame(res)
  res <- res[!is.na(res$padj), ]
  sig <- res[res$padj < padj_cutoff & abs(res$log2FoldChange) > log2fc_cutoff, ]
  unique(sig[[gene_col]])
}
```

Then, we should apply this function to all the contrasts and get the
length to ensure it is still the same as it was previously identified.

``` r
genes_global_drug_naive <- get_sig_genes(res_global_drug_naive_md)
length(genes_global_drug_naive)
```

    [1] 689

``` r
genes_global_drug_resistant <- get_sig_genes(res_global_drug_resistant_md)
length(genes_global_drug_resistant)
```

    [1] 728

``` r
genes_global_baseline <- get_sig_genes(res_global_baseline_md)
length(genes_global_baseline)
```

    [1] 130

``` r
genes_global_interaction <- get_sig_genes(res_global_interaction_md)
length(genes_global_interaction)
```

    [1] 21

``` r
Global_list <- list(
  Interaction = genes_global_interaction,
  Baseline = genes_global_baseline,
  Naive = genes_global_drug_naive,
  Resistant = genes_global_drug_resistant
)

Global_upset <- upset(fromList(Global_list), order.by = "freq", nsets = 4,
  shade.color = "darkmagenta",
  sets.bar.color = "darkmagenta",matrix.color = "darkmagenta", main.bar.color = "darkmagenta")
Global_upset
```

![](Transcriptomics_Workshop_1_Step_1_files/figure-commonmark/Global_upset-1.png)

## Interpretation of global results

Using stringent differential expression criteria (\|log₂ fold change\| ≥
2, adjusted *p* ≤ 0.01), we examined the overlap of genes across the
four contrasts of the global model: baseline resistance, drug response
in naïve cells, drug response in resistant cells, and the
resistance–drug interaction. This analysis revealed a clear partitioning
of transcriptional programs. Baseline resistance was defined by a
relatively limited set of genes (85 genes) that distinguished resistant
from naïve cells independently of treatment, consistent with a stable,
pre-existing resistance state.

In contrast, AMG510 induced a substantial transcriptional response that
was largely shared between naïve and resistant cells (438 genes),
indicating that core aspects of KRAS pathway inhibition remain intact
even in resistant populations.

Notably, large subsets of genes responded to drug treatment in a
condition-specific manner, with 217 genes responding exclusively in
naïve cells and 251 genes responding exclusively in resistant cells,
highlighting a pronounced rewiring of drug-induced transcriptional
programs upon acquisition of resistance.

Interaction-specific effects were rare under these stringent criteria,
with only five genes uniquely exhibiting differential drug responses
between naïve and resistant cells, highlighting the high specificity of
the interaction term.

The near absence of genes shared across all four contrasts (one gene)
further supports the statistical and biological separation of baseline
resistance, drug response, and interaction effects.

Together, these results indicate that resistance is characterized not by
a global loss of drug responsiveness, but by a combination of a stable
baseline transcriptional state and a qualitatively altered,
context-dependent response to KRAS-G12C inhibition.

## Next

**Step 2: Enrichment Analysis**

## References

<div id="refs" class="references csl-bib-body hanging-indent"
entry-spacing="0">

<div id="ref-auguie2017" class="csl-entry">

Auguie, Baptiste, and Anton Antonov. 2017. *gridExtra: Miscellaneous
Functions for "Grid" Graphics*.
<https://cran.r-project.org/web/packages/gridExtra/>.

</div>

<div id="ref-biomart" class="csl-entry">

“biomaRt.” n.d. <http://bioconductor.org/packages/biomaRt/>.

</div>

<div id="ref-conway2017" class="csl-entry">

Conway, Jake R, Alexander Lex, and Nils Gehlenborg. 2017. “UpSetR: An r
Package for the Visualization of Intersecting Sets and Their
Properties.” *Bioinformatics* 33 (18): 2938–40.
<https://doi.org/10.1093/bioinformatics/btx364>.

</div>

<div id="ref-deseq2" class="csl-entry">

“DESeq2.” n.d. <http://bioconductor.org/packages/DESeq2/>.

</div>

<div id="ref-enhanced" class="csl-entry">

“EnhancedVolcano.” n.d.
<http://bioconductor.org/packages/EnhancedVolcano/>.

</div>

<div id="ref-gridpac" class="csl-entry">

“Grid Package - RDocumentation.” n.d.
<https://www.rdocumentation.org/packages/grid/versions/3.6.2>.

</div>

<div id="ref-jawaid2025" class="csl-entry">

Jawaid, Wajid. 2025. *enrichR: Provides an r Interface to ’Enrichr’*.
<https://cran.r-project.org/web/packages/enrichR/index.html>.

</div>

<div id="ref-kalinowski2025" class="csl-entry">

Kalinowski, Tomasz, Kevin Ushey, J. J. Allaire, RStudio, Yuan Tang
\[aut, cph, Dirk Eddelbuettel, et al. 2025. *Reticulate: Interface to
’Python’*.
<https://cran.r-project.org/web/packages/reticulate/index.html>.

</div>

<div id="ref-kassambara2025" class="csl-entry">

Kassambara, Alboukadel. 2025. *Ggpubr: ’Ggplot2’ Based Publication Ready
Plots*. <https://cran.r-project.org/web/packages/ggpubr/>.

</div>

<div id="ref-liu2025b" class="csl-entry">

Liu, Yingzhuo, Yi Ban, and Dingcheng Gao. 2025. “Oligo-CALL: A
Next-Generation Barcoding Platform for Studying Resistance to Targeted
Therapy.” *Science Advances* 11 (45): eadw9990.
<https://doi.org/10.1126/sciadv.adw9990>.

</div>

<div id="ref-love2014" class="csl-entry">

Love, Michael I., Wolfgang Huber, and Simon Anders. 2014. “Moderated
Estimation of Fold Change and Dispersion for RNA-Seq Data with DESeq2.”
*Genome Biology* 15 (12): 550.
<https://doi.org/10.1186/s13059-014-0550-8>.

</div>

<div id="ref-wickham2023a" class="csl-entry">

Wickham, Hadley. 2023. *Plyr: Tools for Splitting, Applying and
Combining Data*. <https://cran.r-project.org/web/packages/plyr/>.

</div>

<div id="ref-wickham2023" class="csl-entry">

Wickham, Hadley, and RStudio. 2023. *Tidyverse: Easily Install and Load
the ’Tidyverse’*. <https://cran.r-project.org/web/packages/tidyverse/>.

</div>

<div id="ref-zhuaut2024" class="csl-entry">

Zhu \[aut, Hao, cre, Thomas Travison, Timothy Tsai, Will Beasley, Yihui
Xie, GuangChuang Yu, et al. 2024. *kableExtra: Construct Complex Table
with ’Kable’ and Pipe Syntax*.
<https://cran.r-project.org/web/packages/kableExtra/>.

</div>

</div>
