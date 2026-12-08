# ==========================================
# Project: RNA-seq Analysis
# Script: setup.R
# Purpose: Initialize project environment
# ==========================================

# 1. Check R environment
print(R.version.string)
print(getwd())

# ==========================================
# 2. Initialize project directories
# ==========================================

folders <- c(
  "data/raw",
  "data/processed",
  "data/metadata",
  "results/qc",
  "results/differential_expression",
  "results/enrichment",
  "figures",
  "docs",
  "tests"
)

for (folder in folders) {
  dir.create(
    folder,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

# ==========================================
# 3. Validate project directories
# ==========================================

for (folder in folders) {
  if (dir.exists(folder)) {
    cat("[OK]", folder, "\n")
  } else {
    cat("[FAILED]", folder, "\n")
  }
}

