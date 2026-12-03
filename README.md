# DESEQ Pipeline

This is a Nextflow pipeline for running a differentially expressed gene analysis (DEG).

# Usage

## Prerequisites

- Nextflow v26+

## Data Preparation

Setup your nextflow.config like this:

```
params {
    deseq2_dds      = "path/to/your/deseq2.dds.RData"
    annotation_GTF  = "path/to/your/genome/annotation.gtf"
    WT_group        = "WT"
    MUT_group       = "MUT"
    padj            = 0.05
    log2FC          = 1.0
    outdir          = "results"
}
```

## Run

```
nextflow run berdal84/deg-pipeline [-r <tag/branch>]
```

> Note: **never** try to pass a params via a command line argument, it would be interpreted as String by Nextflow. Always use `nextflow.config` file.

## Results

You'll find `deg-results.csv` in the `outdir`. Some plots and csv files in dedicated folders.
