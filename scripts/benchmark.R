## =============================================================================
## EDACA benchmark on public TCGA datasets
## -----------------------------------------------------------------------------
## Part 1 downloads 10 TCGA projects from GDC (STAR counts, primary tumours and
##        solid normal tissue) and writes one count file per project plus one
##        EDACA design file for every usable phenotype column.
## Part 2 runs the comparison mode of EDACA on every design file, with the
##        same functions used by the web app (R/edaca_core.R), and evaluates
##        the top-ranked method once on the test set.
##
## Run from the root folder of the app:  source("scripts/benchmark.R")
## =============================================================================

library(TCGAbiolinks)
library(SummarizedExperiment)
library(MLSeq)
library(edgeR)
library(DESeq2)
source("R/edaca_core.R")
source("R/edaca_biology.R")

data_dir    <- "benchmark/data"
results_dir <- "benchmark/results"
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

## ---- Gene lists (can be used with the "list of genes" mode) --------------------

pam50_genes <- unique(c(   # NDC80 was listed twice in the previous version
  "ACTR3B", "ANLN", "BAG1", "BCL2", "BIRC5", "BLVRA", "CCNB1", "CCNE1", "CDC20",
  "CDC45", "CENPF", "CEP55", "CXXC5", "EGFR", "ERBB2", "ESR1", "EXO1", "FGFR4",
  "FOXA1", "GATA3", "GRB7", "KIF2C", "NDC80", "KPNA2", "KRT14", "KRT17", "KRT5",
  "LAMB3", "MAPT", "MDM2", "MELK", "MIA", "MKI67", "MLPH", "MYBL2", "NAT1",
  "ORC6", "PGR", "PHGDH", "PTTG1", "RRM2", "SFRP1", "SLC39A6", "TMEM45B", "TYMS",
  "UBE2C", "UBE2T", "BUB1B", "CDH3"))

extended_bc_genes <- c(
  "AR", "ERBB3", "PIK3CA", "PTEN",                   # hormone & growth signalling
  "AURKA", "TOP2A",                                  # proliferation
  "CD8A", "CD3D", "CXCL9", "GZMB", "CD274",          # immune
  "BRCA1", "BRCA2", "PALB2", "RAD51",                # DNA repair
  "VIM", "ZEB1", "TWIST1")                           # EMT / mesenchymal

combined_bc_genes <- unique(c(pam50_genes, extended_bc_genes))

## =============================================================================
## PART 1. Download and EDACA files
## =============================================================================

### 1. EDACA design matrix (3 rows: sample IDs, class, T/F)
### The split is stratified by class (70/30), as described in the paper.
### Set stratified = FALSE to get the previous simple random split.
make_edaca_design <- function(sample_ids, labels, train_fraction = 0.7,
                              seed = 123, stratified = TRUE) {
  n <- length(sample_ids)
  if (stratified) {
    train_flag <- make_stratified_split(labels, train_fraction, seed)
  } else {
    set.seed(seed)
    train_idx <- sample(seq_len(n), floor(train_fraction * n))
    train_flag <- ifelse(seq_len(n) %in% train_idx, "T", "F")
  }
  design <- rbind(sample_ids, labels, train_flag)
  rownames(design) <- c("sampleID", "class", "train")
  design
}

### 2. Phenotype columns whose name matches one of the keywords
choose_best_label <- function(pheno) {
  candidates <- c("sample_type", "type", "PAM50", "residual_disease",
                  "pathologic_stage", "definition", "descriptor", "specimen",
                  "malignancy", "classification", "OncoSign", "MethyLevel",
                  "mRNA_K4", "response", "gender", "ethnicity", "pathologic_t",
                  "pathologic_pt", "subtype", "stage", "grade", "race")
  available <- colnames(pheno)[grepl(paste(tolower(candidates), collapse = "|"),
                                     tolower(colnames(pheno)))]
  if (length(available) == 0) return(NA)
  available
}

### 3. Download one project
download_tcga_project <- function(project) {
  message("\n===== Processing ", project, " =====")

  query <- tryCatch(
    GDCquery(project = project,
             data.category = "Transcriptome Profiling",
             data.type = "Gene Expression Quantification",
             workflow.type = "STAR - Counts",
             sample.type = c("Primary Tumor", "Solid Tissue Normal")),
    error = function(e) { message("Query error: ", e$message); NULL })
  if (is.null(query)) return(FALSE)

  ok <- tryCatch({ GDCdownload(query, files.per.chunk = 100); TRUE },
                 error = function(e) { message("Download failed: ", e$message); FALSE })
  if (!ok) return(FALSE)

  se <- tryCatch(GDCprepare(query),
                 error = function(e) { message("GDCprepare failed: ", e$message); NULL })
  if (is.null(se)) return(FALSE)

  counts <- assay(se)
  pheno  <- as.data.frame(colData(se))
  ids    <- colnames(counts)

  label_cols <- choose_best_label(pheno)
  if (all(is.na(label_cols))) {
    message("No usable phenotype labels: skipping")
    return(FALSE)
  }
  message("Candidate label columns: ", paste(label_cols, collapse = ", "))

  out <- list(counts = counts, ids = ids, labels = list(), label_cols = label_cols)

  ### keep each label column that has at least 2 classes after removing NA/empty
  for (lab in label_cols) {
    lbl <- pheno[[lab]]
    if (!is.atomic(lbl)) next                       # skip list / nested columns
    lbl <- as.character(lbl)
    valid <- !is.na(lbl) & lbl != ""
    if (length(unique(lbl[valid])) < 2) {
      message("Skipping label ", lab, " (fewer than two classes)")
      next
    }
    ## FIX: ids and labels are now filtered with the same 'valid' vector,
    ## so the two rows of the design file have the same length.
    out$labels[[lab]] <- list(ids = ids[valid], labels = lbl[valid])
  }
  out
}

### 4. Run on the selected TCGA projects
cancer_names <- c("TCGA-UCS", "TCGA-ACC", "TCGA-CHOL", "TCGA-DLBC", "TCGA-KICH",
                  "TCGA-UVM", "TCGA-MESO", "TCGA-THYM", "TCGA-TGCT", "TCGA-BRCA")

for (proj in cancer_names) {
  res <- download_tcga_project(proj)
  if (!is.list(res)) next

  message("In ", proj, " we have ", ncol(res$counts), " samples total.")
  write.table(res$counts, file.path(data_dir, paste0(proj, "_counts.txt")),
              sep = "\t", quote = FALSE)

  for (lab in names(res$labels)) {
    ids <- res$labels[[lab]]$ids
    lbl <- res$labels[[lab]]$labels
    design <- tryCatch(make_edaca_design(ids, lbl), error = function(e) NULL)
    if (is.null(design)) next
    write.table(design, file.path(data_dir, paste0(proj, "_design_", lab, ".txt")),
                sep = "\t", quote = FALSE, col.names = FALSE)
    message("saved design for label ", lab, " (", length(ids), " samples)")
  }
}

## =============================================================================
## PART 2. Benchmark with the EDACA functions
## =============================================================================

bench_params <- list(n_genes = 20, cv_folds = 4, cv_repeats = 1,
                     tune_length = 1, seed = 2128,
                     methods = edaca_default_comparison)

ranking_all <- list()
test_all <- list()

cl <- edaca_parallel_start()   # all cores minus one

design_files <- list.files(data_dir, pattern = "_design_.*\\.txt$", full.names = TRUE)

for (df in design_files) {
  proj  <- sub("_design_.*$", "", basename(df))
  label <- sub("^.*_design_(.*)\\.txt$", "\\1", basename(df))
  message("\n### ", proj, " / ", label)

  counts <- read_counts_file(file.path(data_dir, paste0(proj, "_counts.txt")))
  design <- read_design_file(df)
  v <- tryCatch(validate_inputs(counts, design, cv_folds = bench_params$cv_folds),
                error = function(e) { message("  skipped: ", conditionMessage(e)); NULL })
  if (is.null(v)) next

  cmp <- tryCatch(
    compare_methods(v, methods = bench_params$methods,
                    n_genes = bench_params$n_genes, cv_folds = bench_params$cv_folds,
                    cv_repeats = bench_params$cv_repeats,
                    tune_length = bench_params$tune_length, seed = bench_params$seed,
                    progress = function(i, n, m) message(sprintf("  %2d/%d %s", i, n, m))),
    error = function(e) { message("  failed: ", conditionMessage(e)); NULL })
  if (is.null(cmp)) next

  ranking_all[[df]] <- data.frame(dataset = proj, label = label, cmp$ranking)

  ## The test set is used once, for the method ranked first by CV kappa.
  best <- cmp$ranking$method[!is.na(cmp$ranking$cv_kappa)][1]
  t <- evaluate_chosen(cmp, best)

  ## Majority-class baseline: always predict the most frequent training class.
  train_lab <- v$design$class[v$design$train == "T"]
  majority <- names(which.max(table(train_lab)))
  baseline_acc <- mean(t$predictions$true_class == majority)

  test_all[[df]] <- data.frame(
    dataset = proj, label = label, method = best,
    n_train = sum(v$design$train == "T"), n_test = nrow(t$predictions),
    n_classes = length(unique(v$design$class)),
    test_accuracy = unname(t$overall["Accuracy"]),
    test_kappa = unname(t$overall["Kappa"]),
    test_balanced_accuracy = t$balanced_accuracy,
    test_macro_f1 = t$macro_f1,
    majority_baseline_accuracy = baseline_acc)
}

ranking_all <- do.call(rbind, ranking_all)
test_all <- do.call(rbind, test_all)
write.table(ranking_all, file.path(results_dir, "cv_ranking_all_datasets.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(test_all, file.path(results_dir, "test_results_top_method.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(results_dir, "sessionInfo.txt"))
edaca_parallel_stop(cl)
