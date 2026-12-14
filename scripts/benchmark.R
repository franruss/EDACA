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
### ("sex" finds the sex column of recent GDC releases, e.g. sex_at_birth,
### which replaced "gender" in the demographic data)
choose_best_label <- function(pheno) {
  candidates <- c("sample_type", "type", "PAM50", "residual_disease",
                  "pathologic_stage", "definition", "descriptor", "specimen",
                  "malignancy", "classification", "OncoSign", "MethyLevel",
                  "mRNA_K4", "response", "gender", "sex", "ethnicity", "pathologic_t",
                  "pathologic_pt", "subtype", "stage", "grade", "race")
  available <- colnames(pheno)[grepl(paste(tolower(candidates), collapse = "|"),
                                     tolower(colnames(pheno)))]
  if (length(available) == 0) return(NA)
  available
}

### 3. Download one project

## Folder where GDCdownload() stores the files (its default is "GDCdata").
gdc_dir <- "GDCdata"

## Which files of a GDC query are already in the download folder.
## A file counts as present when a file with the same name exists anywhere
## under the project's folder (GDCdata/<project>/...), whatever the version of
## TCGAbiolinks that wrote it, and is not empty (an interrupted download).
gdc_files_present <- function(query, directory = "GDCdata") {
  res <- TCGAbiolinks::getResults(query)
  proj_dir <- file.path(directory, unique(res$project)[1])
  have <- list.files(proj_dir, recursive = TRUE, full.names = TRUE)
  have <- have[file.size(have) > 0]
  list(n = nrow(res), missing = setdiff(res$file_name, basename(have)))
}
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

  ## Skip the download when every file of the query is already in GDCdata
  chk <- gdc_files_present(query, directory = gdc_dir)
  ok <- TRUE   # defined here, so a leftover check below never sees another 'ok'
  if (length(chk$missing) == 0) {
    message(project, " data already present!")
  } else {
    if (length(chk$missing) < chk$n) {
      message(project, ": ", chk$n - length(chk$missing), " of ", chk$n,
              " files already present, downloading the other ", length(chk$missing))
    }
    ok <- tryCatch({ GDCdownload(query, directory = gdc_dir, files.per.chunk = 100); TRUE },
                   error = function(e) { message("Download failed: ", e$message); FALSE })
    if (!ok) return(FALSE)
  }

  se <- tryCatch(GDCprepare(query, directory = gdc_dir),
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

## Set to FALSE to skip Part 1 and reuse the files already in benchmark/data
## (GDCprepare() of the larger projects takes a long time even with no download).
run_part1 <- TRUE

if (run_part1) for (proj in cancer_names) {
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
## -----------------------------------------------------------------------------
## Corrections compared with the first run:
##  1. class labels are rewritten as plain names (letters, digits, "_") before
##     any model is fitted, and a missing test prediction counts as an error:
##     every metric is computed on ALL test samples;
##  2. for the count-based methods (PLDA, PLDA2, NBLDA, voomDLDA, voomDQDA,
##     voomNSC) the cross-validated kappa used for the ranking is computed by
##     EDACA on its own stratified folds (out-of-fold predictions), not taken
##     from MLSeq; the value reported by MLSeq is kept in 'cv_kappa_mlseq';
##  3. a label that splits the samples exactly like another label of the same
##     project (e.g. sample_type, definition, tissue_type) is run only once,
##     and classes with fewer than 'min_class_n' samples are removed;
##  4. labels that only describe the sample annotation (bench_exclude_labels)
##     are not used, and a count-based method that fails in every EDACA fold
##     gets NA (not 0) as CV kappa.
## =============================================================================

bench_params <- list(n_genes = 300, cv_folds = 4, cv_repeats = 1,
                     tune_length = 1, seed = 2128,
                     min_class_n = 10,   # smaller classes are removed (fix 3)
                     methods = edaca_default_comparison)

## When two labels give the same partition, the first in this list is kept.
## Labels that describe how the sample was annotated, not its biology
## (e.g. specimen_type: "Solid Tissue" vs "Unknown"): not used as tasks.
bench_exclude_labels <- c("specimen_type")

bench_label_priority <- c("sample_type", "definition", "tissue_type",
                          "tumor_descriptor", "shortLetterCode",
                          "sex_at_birth", "gender", "sex")

### Fix 1a. Class labels as plain names: same function as the app
### (edaca_clean_labels() in R/edaca_core.R).
bench_clean_labels <- edaca_clean_labels

### Fix 1b. Metrics on all samples: a missing prediction (NA, or a label that
### is not one of the classes) is a wrong prediction.
### Balanced accuracy = mean over classes of (sensitivity + specificity) / 2,
### macro F1 = mean over classes of F1 (one-vs-rest), as in caret.
bench_metrics <- function(truth, pred) {
  truth <- as.character(truth)
  pred  <- as.character(pred)
  lev <- sort(unique(truth))
  none <- "(no prediction)"
  n_missing <- sum(is.na(pred) | !pred %in% lev)
  pred[is.na(pred) | !pred %in% lev] <- none
  all_lev <- c(lev, none)
  tab <- table(predicted = factor(pred, all_lev), true = factor(truth, all_lev))
  n  <- sum(tab)
  po <- sum(diag(tab)) / n
  pe <- sum(rowSums(tab) * colSums(tab)) / n^2
  tp   <- diag(tab)[lev]
  sens <- tp / colSums(tab)[lev]
  spec <- (n - rowSums(tab)[lev] - colSums(tab)[lev] + tp) / (n - colSums(tab)[lev])
  prec <- tp / rowSums(tab)[lev]
  f1   <- ifelse(prec + sens > 0, 2 * prec * sens / (prec + sens), 0)
  data.frame(n = n, n_missing = n_missing,
             accuracy = po,
             kappa = if (pe < 1) (po - pe) / (1 - pe) else NA_real_,
             balanced_accuracy = mean((sens + spec) / 2, na.rm = TRUE),
             macro_f1 = mean(f1, na.rm = TRUE),
             nir = max(colSums(tab)[lev]) / n)
}

### Fix 2. Cross-validated kappa of the count-based methods from EDACA's own
### folds: now done inside compare_methods() (count_based_cv() in
### R/edaca_core.R), exactly as in the app. MLSeq's value is in 'cv_kappa_mlseq'.

### Fix 3. Signature of the partition defined by a label: the same samples
### split into the same groups give the same signature, whatever the class names.
bench_partition_signature <- function(samples, classes) {
  o <- order(samples)
  cls <- classes[o]
  paste(samples[o], match(cls, unique(cls)), sep = ":", collapse = "|")
}


## ---- Loop over the design files ---------------------------------------------------

ranking_all <- list(); test_all <- list(); pred_all <- list()
label_maps <- list(); skipped <- list()
skip_task <- function(proj, label, why) {
  message("  skipped: ", why)
  skipped[[length(skipped) + 1]] <<- data.frame(dataset = proj, label = label, reason = why)
}

design_files <- list.files(data_dir, pattern = "_design_.*\\.txt$", full.names = TRUE)
proj_of  <- sub("_design_.*$", "", basename(design_files))
label_of <- sub("^.*_design_(.*)\\.txt$", "\\1", basename(design_files))
prio <- match(label_of, bench_label_priority)
prio[is.na(prio)] <- length(bench_label_priority) + 1
design_files <- design_files[order(proj_of, prio, label_of)]

seen <- list()                    # partition signatures already run, per project
counts_proj <- NULL; counts <- NULL

cl <- edaca_parallel_start()      # all cores minus one

for (df in design_files) {
  proj  <- sub("_design_.*$", "", basename(df))
  label <- sub("^.*_design_(.*)\\.txt$", "\\1", basename(df))
  message("\n### ", proj, " / ", label)

  if (label %in% bench_exclude_labels) {
    skip_task(proj, label, "sample annotation, not a biological label")
    next
  }

  design <- read_design_file(df)

  ## fix 1a: plain class names (the correspondence is saved)
  original <- design$class
  design$class <- bench_clean_labels(original)
  map <- unique(data.frame(original = original, used = design$class))
  label_maps[[df]] <- data.frame(dataset = proj, label = label, map[!is.na(map$original), ])

  ## fix 3: classes with too few samples, then labels already run
  n_cls <- table(design$class[!is.na(design$class)])
  small <- names(n_cls)[n_cls < bench_params$min_class_n]
  if (length(n_cls) - length(small) < 2) {
    skip_task(proj, label, sprintf("fewer than 2 classes with at least %d samples",
                                   bench_params$min_class_n))
    next
  }
  keep <- !is.na(design$class) & !design$class %in% small
  sig <- bench_partition_signature(design$sample[keep], design$class[keep])
  if (sig %in% names(seen[[proj]])) {
    skip_task(proj, label, paste("same samples and classes as", seen[[proj]][[sig]]))
    next
  }
  seen[[proj]] <- c(seen[[proj]], setNames(label, sig))

  if (!identical(counts_proj, proj)) {             # read each count file once
    counts <- read_counts_file(file.path(data_dir, paste0(proj, "_counts.txt")))
    counts_proj <- proj
  }
  v <- tryCatch(validate_inputs(counts, design, cv_folds = bench_params$cv_folds,
                                exclude_classes = small),
                error = function(e) { skip_task(proj, label, conditionMessage(e)); NULL })
  if (is.null(v)) next

  cmp <- tryCatch(
    compare_methods(v, methods = bench_params$methods,
                    n_genes = bench_params$n_genes, cv_folds = bench_params$cv_folds,
                    cv_repeats = bench_params$cv_repeats,
                    tune_length = bench_params$tune_length, seed = bench_params$seed,
                    progress = function(i, n, m) message(sprintf("  %2d/%d %s", i, n, m))),
    error = function(e) { skip_task(proj, label, conditionMessage(e)); NULL })
  if (is.null(cmp)) next

  ## fix 2: compare_methods() already ranks the count-based methods by the
  ## kappa of their out-of-fold predictions on EDACA's folds
  rk <- cmp$ranking
  ranking_all[[df]] <- data.frame(dataset = proj, label = label, rk)

  ## The test set is used once, for the method ranked first by CV kappa.
  best <- rk$method[!is.na(rk$cv_kappa)][1]
  if (is.na(best)) { skip_task(proj, label, "no method fitted"); next }
  test_dds <- cmp$prep$test
  truth <- as.character(SummarizedExperiment::colData(test_dds)$condition)
  pred <- tryCatch(as.character(MLSeq::predictClassify(cmp$fits[[best]], test_dds)),
                   error = function(e) rep(NA_character_, length(truth)))
  m <- bench_metrics(truth, pred)               # fix 1b: all test samples

  ## Majority-class baseline: always predict the most frequent training class.
  train_lab <- v$design$class[v$design$train == "T"]
  majority <- names(which.max(table(train_lab)))

  pred_all[[df]] <- data.frame(dataset = proj, label = label, method = best,
                               sample = colnames(test_dds), true_class = truth,
                               predicted_class = pred)
  test_all[[df]] <- data.frame(
    dataset = proj, label = label, method = best,
    cv_source = rk$cv_source[rk$method == best],
    cv_kappa = rk$cv_kappa[rk$method == best],
    n_train = sum(v$design$train == "T"), n_test = m$n,
    n_classes = length(unique(v$design$class)),
    classes_removed = if (length(small)) paste(small, collapse = ";") else "",
    test_accuracy = m$accuracy, test_kappa = m$kappa,
    test_balanced_accuracy = m$balanced_accuracy, test_macro_f1 = m$macro_f1,
    test_nir = m$nir, majority_baseline_accuracy = mean(truth == majority),
    n_missing_predictions = m$n_missing)
}

edaca_parallel_stop(cl)

save_table <- function(x, name) {
  if (length(x) == 0) return(invisible(NULL))
  write.table(do.call(rbind, x), file.path(results_dir, name),
              sep = "\t", quote = FALSE, row.names = FALSE)
}
save_table(ranking_all, "cv_ranking_all_datasets.txt")
save_table(test_all,    "test_results_top_method.txt")
save_table(pred_all,    "test_predictions_top_method.txt")
save_table(label_maps,  "class_label_map.txt")
save_table(skipped,     "skipped_tasks.txt")
writeLines(c(sprintf("%s = %s", names(bench_params)[names(bench_params) != "methods"],
                     unlist(bench_params[names(bench_params) != "methods"])),
             paste("methods =", paste(bench_params$methods, collapse = ", ")), "",
             capture.output(sessionInfo())),
           file.path(results_dir, "sessionInfo.txt"))
