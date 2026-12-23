# ==========================================
# Project: RNA-seq Analysis
# Script: airway-eda.R
# Purpose: Explore Data Analysis
# ==========================================

# 1. Load required dataset
library(SummarizedExperiment)

# 2. Load the dataset
data(airway, package = "airway")

# 3. Examine the experimental metadata
sample_info <- as.data.frame(colData(airway))

head(sample_info)

table(sample_info$dex)

# 4. Inspect dataset dimension
dim(assay(airway))