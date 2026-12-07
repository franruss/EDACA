## =============================================================================
## Build the ready-made models shown in the "Predict new samples" tab
## -----------------------------------------------------------------------------
## 1. CMS (colorectal consensus molecular subtypes) from the TCGA-COAD example
##    data of the app. The CMS labels were assigned with CMScaller, so this
##    model learns to reproduce CMScaller on raw counts; samples labelled
##    "NotClassified" are excluded. Gene identifiers: gene symbols.
## 2. PAM50 (breast cancer intrinsic subtypes) from TCGA-BRCA primary tumours,
##    using the PAM50 genes, with the subtypes published by TCGA
##    (column paper_BRCA_Subtype_PAM50). Gene identifiers: Ensembl (GDC STAR counts).
##
## For each model the algorithm is chosen by cross-validated kappa on the
## training samples (comparison mode); the test set is used once, for the
## chosen algorithm, and its results are stored in the model.
##
## Run from the root folder of the app:  source("scripts/build_pretrained_models.R")
## =============================================================================

library(MLSeq)
library(edgeR)
library(DESeq2)
source("R/edaca_core.R")
source("R/edaca_biology.R")

dir.create("models", showWarnings = FALSE)
cl <- edaca_parallel_start()

## Train by comparison mode, evaluate the best method once, save the model.
build_model <- function(v, out_file, data_name, excluded, gene_mode = "variance",
                        n_genes = 300, gene_list = NULL) {
  cmp <- compare_methods(v, methods = edaca_default_comparison, gene_mode = gene_mode,
                         n_genes = n_genes, gene_list = gene_list,
                         cv_folds = 5, cv_repeats = 2, tune_length = 4, seed = 2128,
                         progress = function(i, n, m) message(sprintf("  %2d/%d %s", i, n, m)))
  print(utils::head(cmp$ranking, 5))
  best <- cmp$ranking$method[!is.na(cmp$ranking$cv_kappa)][1]
  fit <- cmp$fits[[best]]
  test <- evaluate_chosen(cmp, best)
  params <- c(cmp$params, list(method = best))
  res <- list(fit = fit, prep = cmp$prep, params = params, cv = cv_performance(fit), test = test)
  imp <- tryCatch(gene_importance(res, "model"), error = function(e) NULL)
  model <- package_edaca_model(fit, cmp$prep, params, res$cv, test, data_name = data_name,
                               excluded_classes = excluded, importance = imp)
  save_edaca_model(model, out_file)
  message("Saved ", out_file)
  cat(format_model_card(model), "\n\n")
  invisible(model)
}

## ---- 1. CMS from the example data ------------------------------------------------

counts <- read_counts_file("data_mrna_seq_read_counts.txt.gz")
design <- read_design_file("design_data_mrna_seq_read_counts.txt")
v <- validate_inputs(counts, design, cv_folds = 5, exclude_classes = "NotClassified")
v$design$train <- make_stratified_split(v$design$class, 0.7, seed = 123)
build_model(v, "models/CMS_TCGA-COAD.rds",
            data_name = "TCGA-COAD (CMS labels from CMScaller)", excluded = "NotClassified")

## ---- 2. PAM50 from TCGA-BRCA ----------------------------------------------------------

brca_counts_file <- "benchmark/data/TCGA-BRCA_counts.txt"
brca_design_file <- "benchmark/data/TCGA-BRCA_design_paper_BRCA_Subtype_PAM50.txt"

if (!file.exists(brca_counts_file) || !file.exists(brca_design_file)) {
  ## Not downloaded by scripts/benchmark.R yet: download only what is needed.
  library(TCGAbiolinks)
  library(SummarizedExperiment)
  query <- GDCquery(project = "TCGA-BRCA", data.category = "Transcriptome Profiling",
                    data.type = "Gene Expression Quantification",
                    workflow.type = "STAR - Counts", sample.type = "Primary Tumor")
  GDCdownload(query, files.per.chunk = 100)
  se <- GDCprepare(query)
  lab <- as.character(colData(se)$paper_BRCA_Subtype_PAM50)
  ok <- !is.na(lab) & lab != "" & lab != "NA"
  dir.create(dirname(brca_counts_file), recursive = TRUE, showWarnings = FALSE)
  write.table(assay(se)[, ok], brca_counts_file, sep = "\t", quote = FALSE)
  write.table(rbind(sampleID = colnames(se)[ok], class = lab[ok], train = "T"),
              brca_design_file, sep = "\t", quote = FALSE, col.names = FALSE)
}

pam50_genes <- c("ACTR3B", "ANLN", "BAG1", "BCL2", "BIRC5", "BLVRA", "CCNB1", "CCNE1",
                 "CDC20", "CDC6", "CDH3", "CENPF", "CEP55", "CXXC5", "EGFR", "ERBB2",
                 "ESR1", "EXO1", "FGFR4", "FOXA1", "FOXC1", "GPR160", "GRB7", "KIF2C",
                 "KRT14", "KRT17", "KRT5", "MAPT", "MDM2", "MELK", "MIA", "MKI67", "MLPH",
                 "MMP11", "MYBL2", "MYC", "NAT1", "NDC80", "NUF2", "ORC6", "PGR", "PHGDH",
                 "PTTG1", "RRM2", "SFRP1", "SLC39A6", "TMEM45B", "TYMS", "UBE2C", "UBE2T")

counts <- read_counts_file(brca_counts_file)
design <- read_design_file(brca_design_file)
## keep primary tumours only (TCGA sample type 01) and one aliquot per sample
design <- design[substr(design$sample, 14, 15) == "01", ]
design <- design[!duplicated(substr(design$sample, 1, 15)), ]
design$train <- make_stratified_split(design$class, 0.7, seed = 123)
v <- validate_inputs(counts, design, cv_folds = 5)
build_model(v, "models/PAM50_TCGA-BRCA.rds",
            data_name = "TCGA-BRCA primary tumours (TCGA PAM50 subtypes)", excluded = NULL,
            gene_mode = "list", gene_list = pam50_genes)

edaca_parallel_stop(cl)
