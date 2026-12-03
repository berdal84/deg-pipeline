# DESEQ Pipeline

This is a Nextflow pipeline for running a differentially expressed gene analysis (DEG).

# Usage

## Prerequisites

- Nextflow v26+

## Data Preparation

Setup your nextflow.config like this:

```
params {
    input  = "deseq2.dds.RData"
    output = "output.txt"
    WT_group = "WT"
    MUT_group = "MUT"
}
```

## Run

```
nextflow run berdal84/deg-pipeline [-r <tag/branch>]
```

> Note: **never** try to pass a params via a command line argument, it would be interpreted as String by Nextflow. Always use `nextflow.config` file.

## Results

TODO
