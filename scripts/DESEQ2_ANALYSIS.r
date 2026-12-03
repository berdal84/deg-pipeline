#
# DEG_Analysis
# from https://nf-co.re/rnaseq/latest/docs/usage/differential_expression_analysis/de_rstudio
# Edited by Berenger Dalle-Cort, berenger@42borgata.com
#

args <- commandArgs(trailingOnly = TRUE)

# Check if arguments were supplied
if (length(args) != 3 ) {
  print("<command> <path/to/deseq2.dds.rdata> <WT_group> <WT_group>")
  stop("3 arguments must be supplied.", call. = FALSE)
}

# Access arguments by position (all values arrive as strings)
deseq2_path <- args[1]
WT_group <- args[2]
MUT_group <- args[3]

print(paste("deseq2_path: ", deseq2_path, ", WT_group: ", WT_group, ", MUT_group: ", MUT_group))

#### Setup logs output ####
# Send all outputs to a file for follow-up
sink(file = "deg-results.logs.txt")

#### Constants ####
PADJ_LIMIT             <- 0.05 # to trim data
LOG2_FOLD_CHANGE_LIMIT <- 1.0  # to trim data

#### Loading libraries ####

#### Install libraries ####

# You might have to run this once in an interactive session:
# install.packages(c("tidyverse", pheatmap", "RColorBrewer", "ggrepel"`))
library("tidyverse")            # tidyverse: collection of R packages for data manipulation, visualization and modeling
library("pheatmap")             # pheatmap: package for creating heatmaps, which will be used to visualise the results
library("RColorBrewer")         # RColorBrewer: package for creating color palettes, which will be used to customise the heatmaps
library("ggrepel")              # ggrepel: package that provides geoms for ggplot2 to repel overlapping text labels in the plots # nolint: line_length_linter.
library("dplyr")                # for filtering

# DESEq should be installed via
# BiocManager::install("DESeq2")
# BiocManager::install("biomaRt")
library("DESeq2")               # DESeq2: package for differential gene expression analysis
library("biomaRt" )            # To append gene name column (using ensembl IDs)

#### Import the dds obtained from nfcore/rnaseq ####

load(deseq2_path)

#### dds inspection ####
 
head(counts(dds))   # to check the raw counts
colData(dds)        # to check the sample info
design(dds)         # to check the design formula

#### Creation of metadata starting from the dds colData ####
 
metadata <- DataFrame(
    sample = colData(dds)$sample,
    condition = colData(dds)$Group1
    # replica = colData(dds)$Group2 (we have no replica in our samples, so Group2 does not exist)
)
rownames(metadata) <- colnames(counts(dds)) # Assign names to rows of metadata
colData(dds) <- metadata                    # Fill the dds colData with the generated metadata


#### Check that sample names match in both files ####
 
all(colnames(dds$counts) %in% rownames(metadata))   # Must be TRUE
all(colnames(dds$counts) == rownames(metadata))     # Must be TRUE

#### Creation of a new dds ####

# Note: we replace dds to avoid having multiple dds in this script 
dds <- DESeqDataSet(dds, design = ~ condition )
 
# dds inspection
head(counts(dds))   # to check the raw counts
colData(dds)        # to check the sample info
design(dds)         # to check the design formula

#### Pre-filtering ####
 
smallestGroupSize <- 3                                  # Select a minimal number of samples = 3
keep <- rowSums(counts(dds) >= 10) >= smallestGroupSize # Select genes with a sum counts of at least 10 in 3 samples
dds  <- dds[keep,]                                      # Keep only the genes that pass the threshold

#### Run the DESeq2 analysis ####
 
dds <- DESeq(dds)

#### Differential expression analysis step-by-step ####
 
dds <- estimateSizeFactors(dds)
dds <- estimateDispersions(dds)
dds <- nbinomWaldTest(dds)

#### Transform normalised counts for data visualisation ####
# A user can choose among vst and rlog. In this tutorial we will work with rlog transformed data.
 
rld <- rlog(dds, blind = TRUE)

#### Plot PCA ####
 
pca_plot <- plotPCA(rld, intgroup = "condition")
ggsave(
  "PCA_plot.png",
  plot = pca_plot, width = 6, height = 5, dpi = 300) # Save the plot

#### Plot sample to sample distance (hierarchical clustering) ####
 
# Extract the matrix of rlog-transformed counts from the rld object
 
sampleDists <- dist(t(assay(rld)))  # Calculate pairwise distances between samples using the dist() function with Euclidean distance as the default method. By transposing the matrix with t(), we ensure that samples become rows and genes become columns, so that the dist function computes pairwise distances between samples.
 
# Convert distances to a matrix
 
sampleDistMatrix <- as.matrix(sampleDists)
 
# Set the row and column names of the distance matrix
 
rownames(sampleDistMatrix) <- paste(rld$condition, rld$replica, sep = "_")
 
colnames(sampleDistMatrix) <- paste(rld$condition, rld$replica, sep = "_")
 
# Define a color palette for the heatmap
 
colors <- colorRampPalette(rev(brewer.pal(9, "Greens")))(255) # function from RColorBrewer package 
clustering_plot <- pheatmap(sampleDistMatrix,
                            clustering_distance_rows = sampleDists,
                            clustering_distance_cols = sampleDists,
                            col = colors,
                            fontsize_col = 8,
                            fontsize_row = 8) # Create the heatmap
ggsave("clustering_plot.png", plot = clustering_plot, width = 6, height = 5, dpi = 300) # Save the plot

#### Inspect the normalised counts ####
 
# Display the first few rows of the normalised counts to inspect the data
 
head(counts(dds, normalized = TRUE))
 
# Display the first few rows of the raw counts (not normalised) to compare with the normalised counts
 
head(counts(dds)) 
normalised_counts <- as_tibble(counts(dds, normalized = TRUE)) # Convert the normalised counts from the DESeq2 object to a tibble
normalised_counts$gene <- rownames(counts(dds)) # Add a column for gene names to the normalised counts tibble

write.csv(normalised_counts, file = "normalised_counts.csv")

#### Extract results table from the dds object ####

resultsNames(dds) # DESeq2 function to extract the name of the contrast
res <- results(dds, contrast=c("condition", MUT_group, WT_group) )

head(res)               # Visualise the results
summary(res)            # Summarise the results showing the number of tested genes (genes with non-zero total read count), the genes up- and down-regulated at the selected threshold (alpha) and the number of genes excluded by the multiple testing due to a low mean count 

res$ensembl_gene_id_version <- rownames(res) # Add gene names as a new column to the results table # nolint: line_length_linter.

res <- as_tibble(res)

#### Add extra columns from ensembl (name/symbol, description, etc.) ####

# Note: emsembl.org is VERY often unavailable.
#       It might be insteresting to extract info from the same GTF that was used
#       to perform the rnaseq.
# gtf <- read.table('gencode.v39.annotation.gtf', header = FALSE, sep = '\t')
# head(gtf)

# Extract gene_id from gene_id_version
# Our data has id starting with ENSGXXXXX.VERSION with G
# for gene (vs ENSTXXX with T for transcript)
id_version <- str_split_fixed(res$ensembl_gene_id_version, "[.]", 2)
head(id_version)
res$ensembl_gene_id <- id_version[, 1] # one-based indexed
res$ensembl_gene_version <- id_version[, 2]

# filter out when version ends with PAR_Y
# We don't need those genes, out samples are female
# (see discussion https://www.biostars.org/p/398174/)
res <- res |> filter_out(grepl("PAR_Y$", ensembl_gene_version))
print(unique(res$ensembl_gene_version))
head(res)

# getBM fails often, so we'll save a raw version of the CSV
write.csv(res, file = "deg-results-raw.csv") # unannotated, safe

# REMOVE ME!!
write.csv(res, file = "deg-results.csv")
quit()
# REMOVE ME!!

# Query Ensembl API to get additionnal info about our genes
mart <- biomaRt::useMart("ensembl")
biomaRt::listDatasets(mart)
mart <- biomaRt::useMart("ensembl", dataset = "hsapiens_gene_ensembl")

mart_res <- biomaRt::getBM(
  attributes = c(
    "ensembl_gene_id",
    "external_gene_name", # use listAttributes(mart) to know possible values
    "description",
    "gene_biotype"
  ),
  values  = res$ensembl_gene_id,
  mart = mart
)

head(mart_res)

# Merge data from Ensembl
res <- left_join(res, mart_res, by = "ensembl_gene_id")

# Give alias to large column names
res <- res |>
  rename(
    "ensembl_gene_id"     = "id",
    "ensembl_gene_version" = "version",
    "external_gene_name"  = "name",
    "gene_biotype"        = "biotype"
  )

# Move name and biotype as first columns
res <-  res |>
        relocate(name) |>
        relocate(biotype, .after = name)

# Write CSV file
head(res)
write.csv(res, file = "deg_results.csv")
