#
# DEG_Analysis
# from https://nf-co.re/rnaseq/latest/docs/usage/differential_expression_analysis/de_rstudio
# Edited by Berenger Dalle-Cort, berenger@42borgata.com
#

#### Setup logs output ####
# Send all outputs to a file for follow-up
sink(file = "logs.txt")

# Get command line arguments
args <- commandArgs(trailingOnly = TRUE)

# Build a named list from --key value pairs
parse_args <- function(args) {
  if (length(args) %% 2 != 0) {
    stop("Arguments must come in '--name value' pairs.", call. = FALSE)
  }
  keys   <- sub("^--", "", args[seq(1, length(args), 2)])
  values <- args[seq(2, length(args), 2)]
  stats::setNames(as.list(values), keys)
}

argv <- parse_args(args)

usage <- paste(
  "Usage: Rscript DESEQ2_ANALYSIS.r\n",
  "   --deseq2_dds <path/to/deseq2.dds.RData>\n",
  "   --WT_group <control>\n",
  "   --MUT_group <treatment>\n",
  "   --annotation_GTF <path/to/annotation.gtf>\n",
  "   [--padj <0.05>]\n",
  "   [--log2FC <1.0>]\n"
)

required <- c("deseq2_dds", "WT_group", "MUT_group", "annotation_GTF")
missing  <- required[!required %in% names(argv)]
if (length(missing) > 0) {
  warning("Missing required arguments: ", paste(missing, collapse = ", "), "\n")
  message(usage)
  stop("Missing argument(s), see messages above.", call. = FALSE)
}

deseq2_dds     <- argv$deseq2_dds
WT_group       <- argv$WT_group
MUT_group      <- argv$MUT_group
annotation_GTF <- argv$annotation_GTF

padj   <- if (!is.null(argv$padj))    as.numeric(argv$padj)    else 0.05
log2FC <- if (!is.null(argv$log2FC))  as.numeric(argv$log2FC)  else 1.0

print(paste(
   "deseq2_dds:"      , deseq2_dds,
  ", annotation_GTF:" , annotation_GTF,
  ", WT_group:"       , WT_group,
  ", MUT_group:"      , MUT_group,
  ", padj:"           , padj,
  ", log2FC:"         , log2FC
))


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

load(deseq2_dds)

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
  "PCA-plot.png",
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
ggsave("clustering-plot.png", plot = clustering_plot, width = 6, height = 5, dpi = 300) # Save the plot

#### Inspect the normalised counts ####
 
# Display the first few rows of the normalised counts to inspect the data
 
head(counts(dds, normalized = TRUE))
 
# Display the first few rows of the raw counts (not normalised) to compare with the normalised counts
 
head(counts(dds)) 
normalised_counts <- as_tibble(counts(dds, normalized = TRUE)) # Convert the normalised counts from the DESeq2 object to a tibble
normalised_counts$gene <- rownames(counts(dds)) # Add a column for gene names to the normalised counts tibble

write.csv(normalised_counts, file = "normalised-counts.csv")

#### Extract results table from the dds object ####

resultsNames(dds) # DESeq2 function to extract the name of the contrast
res <- results(dds, contrast=c("condition", MUT_group, WT_group) )

head(res)               # Visualise the results
summary(res)            # Summarise the results showing the number of tested genes (genes with non-zero total read count), the genes up- and down-regulated at the selected threshold (alpha) and the number of genes excluded by the multiple testing due to a low mean count 

res$ensembl_gene_id_version <- rownames(res) # Add gene names as a new column to the results table # nolint: line_length_linter.

res <- as_tibble(res)

#### Add extra columns from ensembl (name/symbol, description, etc.) ####


# Split ensembl_gene_id_version to get id and version in seperate cols
id_version <- str_split_fixed(res$ensembl_gene_id_version, "[.]", 2)
head(id_version)
res$ensembl_gene_id <- id_version[, 1] # one-based indexed
res$ensembl_gene_version <- id_version[, 2]

# Filter out when version ends with PAR_Y
# We don't need those genes, out samples are female
# (see discussion https://www.biostars.org/p/398174/)
res <- res |> filter_out(grepl("PAR_Y$", ensembl_gene_version))
print(unique(res$ensembl_gene_version))
head(res)

# In case the following code fails, we save an intermediate result
write.csv(res, file = "deg-results-unannotated.csv") # unannotated

# Retreive gene info from the GTF ---------------------------------------------------------------------------------------------------
gtf <- read.delim(
  annotation_GTF,
  header = FALSE,
  comment.char = "#"
)
gtf <- gtf[gtf$V3 == "gene", ] # Keep only "gene" feature rows
attrs <- gtf$V9 # Attributes look like: gene_id "ENSG00000223972.5"; gene_name "DDX11L1"; gene_biotype "transcribed_unprocessed_pseudogene"; ...
extract_attr <- function(x, key) {
  sub(paste0('.*?', key, ' "([^"]*)".*'), "\\1", x)
}
annotations <- tibble(
  ensembl_gene_id    = str_remove(extract_attr(attrs, "gene_id"), "\\.\\d+$"),
  external_gene_name = extract_attr(attrs, "gene_name"),
  gene_biotype       = extract_attr(attrs, "gene_biotype"),
  description        = extract_attr(attrs, "description")
) |>
  distinct(ensembl_gene_id, .keep_all = TRUE)

# Merge annotations
res <- left_join(res, annotations, by = "ensembl_gene_id")


# Give alias to large column names  ---------------------------------------------------------------------------------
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

# Write CSV file  ---------------------------------------------------------------------------------------------------
head(res)
write.csv(res, file = "deg-results.csv")
