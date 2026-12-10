# ==========================================
# Project: RNA-seq Analysis
# Script: data_inspection.R
# Purpose: Initial RNA-seq data inspection
# ==========================================

# 1. Load required packages
library(SummarizedExperiment)
library(airway)

# 2. Load RNA-seq dataset
data(airway, package = "airway")

# Assign dataset to an object
se <- airway

# 3. Extract gene expression count matrix
counts_raw <- assay(se)

# 4. Extract sample metadata
metadata_raw <- as.data.frame(colData(se))

# 5. Extract gene annotations
genes_raw <- as.data.frame(rowData(se))

# Inspect metadata
print(metadata_raw)

# Inspect available variables
colnames(metadata_raw)

# Check dimensions
dim(metadata_raw)

# ==========================================
# Experimental design inspection
# ==========================================

cat("\n--- TREATMENT DISTRIBUTION ---\n")
print(table(metadata_raw$dex))

cat("\n--- CELL LINE DISTRIBUTION ---\n")
print(table(metadata_raw$cell))

cat("\n--- EXPERIMENTAL DESIGN ---\n")
print(table(metadata_raw$cell, metadata_raw$dex))

cat("\n--- ALBUTEROL TREATMENT ---\n")
print(table(metadata_raw$albut))

cat("\n--- SEQUENCING READ LENGTH ---\n")
print(summary(metadata_raw$avgLength))

# ==========================================
# Gene annotation inspection
# ==========================================

genes_raw <- as.data.frame(rowData(se))

cat("\n--- GENE ANNOTATION DIMENSIONS ---\n")
print(dim(genes_raw))

cat("\n--- ANNOTATION VARIABLES ---\n")
print(colnames(genes_raw))

cat("\n--- GENE ANNOTATION PREVIEW ---\n")
print(head(genes_raw))

# ==========================================
# Missing values inspection
# ==========================================

cat("\n--- MISSING VALUES ---\n")

# Count matrix
cat("Missing count values:",
    sum(is.na(counts_raw)), "\n")

# Sample metadata
cat("\nMissing values by metadata variable:\n")
print(colSums(is.na(metadata_raw)))

# Gene annotations
cat("\nMissing values by annotation variable:\n")
print(colSums(is.na(genes_raw)))

# ==========================================
# Data integrity validation
# ==========================================

cat("\n--- DATA INTEGRITY VALIDATION ---\n")

# Validate sample identifiers
cat("Sample identifiers match:",
    identical(colnames(counts_raw),
              rownames(metadata_raw)), "\n")

# Validate gene identifiers
cat("Gene identifiers match:",
    identical(rownames(counts_raw),
              rownames(genes_raw)), "\n")

# ==========================================
# Duplicate identifiers inspection
# ==========================================

cat("\n--- DUPLICATE IDENTIFIERS ---\n")

cat("Duplicate gene IDs:",
    sum(duplicated(rownames(counts_raw))), "\n")

cat("Duplicate sample IDs:",
    sum(duplicated(colnames(counts_raw))), "\n")


# ==========================================
# Raw count validation
# ==========================================

cat("\n--- RAW COUNT VALIDATION ---\n")

cat("Numeric count matrix:",
    is.numeric(counts_raw), "\n")

cat("Negative count values:",
    sum(counts_raw < 0), "\n")

cat("Non-integer count values:",
    sum(counts_raw != floor(counts_raw)), "\n")

cat("Minimum count:",
    min(counts_raw), "\n")

cat("Maximum count:",
    max(counts_raw), "\n")

# ==========================================
# Library size inspection
# ==========================================

cat("\n--- LIBRARY SIZES ---\n")

library_sizes <- colSums(counts_raw)

print(library_sizes)

cat("\nLibrary size summary:\n")
print(summary(library_sizes))

# ==========================================
# Zero-expression gene inspection
# ==========================================

cat("\n--- ZERO-EXPRESSION GENES ---\n")

# Total count for each gene across samples
gene_totals <- rowSums(counts_raw)

# Identify genes with zero total counts
zero_genes <- sum(gene_totals == 0)

# Calculate percentage
zero_percentage <- zero_genes / nrow(counts_raw) * 100

cat("Total gene features:", nrow(counts_raw), "\n")
cat("All-zero genes:", zero_genes, "\n")
cat("Percentage of all-zero genes:",
    round(zero_percentage, 2), "%\n")

# ==========================================
# Final validation checkpoint
# ==========================================

stopifnot(
  identical(colnames(counts_raw),
            rownames(metadata_raw)),

  identical(rownames(counts_raw),
            rownames(genes_raw)),

  !anyDuplicated(rownames(counts_raw)),

  !anyDuplicated(colnames(counts_raw)),

  is.numeric(counts_raw),

  !anyNA(counts_raw),

  all(counts_raw >= 0),

  all(counts_raw == floor(counts_raw))
)

cat("\nData validation completed successfully.\n")