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
## Run it with source("scripts/benchmark.R") or the Source button of RStudio:
## the script moves to the root folder of the app that contains it, so every
## relative path (R/, GDCdata/, benchmark/) points inside that folder, even
## if R was started in another folder (e.g. an older copy of EDACA).
## =============================================================================

## ---- Root folder of the app: the folder above scripts/ --------------------------
local({
  this_file <- tryCatch(normalizePath(sys.frame(1)$ofile, winslash = "/"),
                        error = function(e) NA_character_)
  if (is.na(this_file) && requireNamespace("rstudioapi", quietly = TRUE) &&
      rstudioapi::isAvailable()) {
    p <- rstudioapi::getSourceEditorContext()$path
    if (nzchar(p) && grepl("benchmark\\.R$", p)) this_file <- normalizePath(p, winslash = "/")
  }
  if (!is.na(this_file)) setwd(dirname(dirname(this_file)))
})
if (!file.exists("R/edaca_core.R")) {
  stop("Cannot find R/edaca_core.R in ", getwd(),
       ". Open the EDACA folder (e.g. setwd(\"C:/.../EDACA_v0.2.0\")) and run source(\"scripts/benchmark.R\").")
}
message("EDACA folder: ", normalizePath(getwd(), winslash = "/"))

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

## pam50_genes (Parker et al. 2009) is defined in R/edaca_biology.R, sourced above.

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

## Folder where GDCdownload() stores the files (its default is "GDCdata"),
## as a full path, so it does not depend on how the script is started.
gdc_dir <- normalizePath("GDCdata", winslash = "/", mustWork = FALSE)
message("GDC download folder: ", gdc_dir,
        if (dir.exists(gdc_dir)) "" else "  (not found: files will be downloaded here)")
## Windows refuses paths longer than 260 characters unless long paths are
## enabled; GDC adds up to about 180 characters (project, category, type,
## file id, file name), so the GDC folder itself must stay under ~80.
if (.Platform$OS.type == "windows" && nchar(gdc_dir) > 75) {
  message("Warning: the path of the GDC folder is long (", nchar(gdc_dir), " characters). ",
          "On Windows the full paths of the GDC files may exceed 260 characters: ",
          "move the EDACA folder closer to the root of the disk (e.g. C:/EDACA) or enable long paths.")
}

## Which files of a GDC query are already in the download folder.
## GDCdownload() saves each file as <folder>/<project>/.../<file id>/<file name>.
## A file counts as present when a non-empty file with the same name, or a
## folder named with its GDC file id, exists anywhere under <folder>/<project>,
## whatever the version of TCGAbiolinks that wrote it.
gdc_files_present <- function(query, project, directory = gdc_dir) {
  res <- TCGAbiolinks::getResults(query)
  proj_dir <- file.path(directory, project)
  have <- list.files(proj_dir, recursive = TRUE, full.names = TRUE)
  ## file.size() can return NA on Windows for very long paths even when
  ## list.files() sees the file: such a file counts as present
  sz <- file.size(have)
  have <- have[is.na(sz) | sz > 0]
  file_ids <- if (!is.null(res$id)) res$id else res$file_id
  present <- res$file_name %in% basename(have) | file_ids %in% basename(dirname(have))
  list(n = nrow(res), n_local = length(have), present = present,
       missing = res$file_name[!present], local_example = utils::head(basename(have), 2))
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

  ## Skip the download when every file of the query is already in GDCdata;
  ## otherwise download only the missing files.
  chk <- gdc_files_present(query, project, directory = gdc_dir)
  ok <- TRUE   # defined here, so a leftover check below never sees another 'ok'
  if (length(chk$missing) == 0) {
    message(project, " data already present!")
  } else {
    message(project, ": ", chk$n - length(chk$missing), " of ", chk$n,
            " files already present (", chk$n_local, " files in ",
            file.path(gdc_dir, project), "), downloading the other ", length(chk$missing))
    if (chk$n_local > 0 && length(chk$missing) == chk$n) {
      message("  None of the local files matches the current GDC release. Example of a file GDC expects: ",
              chk$missing[1], "; example of a local file: ", paste(chk$local_example, collapse = ", "),
              ". GDC may have replaced the files: to keep the old data and only add the sex labels, ",
              "set run_part1 <- FALSE and add_sex_labels <- TRUE.")
    }
    q_missing <- query
    q_missing$results[[1]] <- q_missing$results[[1]][!chk$present, , drop = FALSE]
    ok <- tryCatch({ GDCdownload(q_missing, directory = gdc_dir, files.per.chunk = 100); TRUE },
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

## -----------------------------------------------------------------------------
## PART 1b. Add the sex labels only, without downloading the counts again.
## Reads the sex of each patient from the GDC clinical data (a small query, no
## count files) and writes one design file per project for the samples already
## in benchmark/data/<project>_counts.txt. Recent GDC releases call the column
## sex_at_birth; older ones gender.
## -----------------------------------------------------------------------------
add_sex_labels <- FALSE

if (add_sex_labels) for (proj in cancer_names) {
  counts_file <- file.path(data_dir, paste0(proj, "_counts.txt"))
  if (!file.exists(counts_file)) { message(proj, ": no counts file, skipped"); next }
  ids <- strsplit(readLines(counts_file, n = 1), "\t")[[1]]
  ids <- ids[ids != ""]
  clin <- tryCatch(TCGAbiolinks::GDCquery_clinic(proj, type = "clinical"),
                   error = function(e) { message(proj, ": clinical query failed: ", e$message); NULL })
  if (is.null(clin)) next
  sex_col <- intersect(c("sex_at_birth", "gender", "sex"), colnames(clin))[1]
  if (is.na(sex_col)) {
    message(proj, ": no sex column in the clinical data. Columns with 'sex' or 'gender': ",
            paste(grep("sex|gender", colnames(clin), value = TRUE, ignore.case = TRUE), collapse = ", "))
    next
  }
  lbl <- as.character(clin[[sex_col]][match(substr(ids, 1, 12), clin$submitter_id)])
  valid <- !is.na(lbl) & lbl != "" & !tolower(lbl) %in% c("not reported", "unknown")
  if (length(unique(lbl[valid])) < 2) {
    message(proj, ": only one sex (", paste(unique(lbl[valid]), collapse = ", "), "), skipped")
    next
  }
  design <- make_edaca_design(ids[valid], lbl[valid])
  write.table(design, file.path(data_dir, paste0(proj, "_design_", sex_col, ".txt")),
              sep = "\t", quote = FALSE, col.names = FALSE)
  message(proj, ": saved design for label ", sex_col, " (", sum(valid), " samples: ",
          paste(names(table(lbl[valid])), table(lbl[valid]), collapse = ", "), ")")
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
##     gets NA (not 0) as CV kappa;
##  5. PLDA, PLDA2 and NBLDA use DESeq size factors: with TMM, MLSeq cancels
##     the differences between classes (see count_normalization() in
##     R/edaca_core.R). Three values per hyperparameter are tried (one before);
##  6. values such as "not reported" or "Unknown" are missing labels, not classes;
##  7. clinical and molecular labels are studied on primary tumours only, one
##     sample per patient: a normal sample carries the stage, sex or race of its
##     patient, so it could be in training and the tumour of the same patient in
##     test. Tissue labels (tumour vs normal) keep both kinds of sample;
##  8. the 70/30 split is made by patient: all the samples of a patient are in
##     training or all in test. The T/F row written by Part 1 is not used.
## =============================================================================

bench_params <- list(n_genes = 100, cv_folds = 4, cv_repeats = 1,
                     tune_length = 3, seed = 2128,
                     train_fraction = 0.7, split_seed = 123,
                     min_class_n = 10,   # smaller classes are removed (fix 3)
                     methods = edaca_default_comparison)

## When two labels give the same partition, the first in this list is kept.
## Labels that describe how the sample was annotated, not its biology
## (e.g. specimen_type: "Solid Tissue" vs "Unknown"): not used as tasks.
## paper_gender / paper_Gender repeat sex_at_birth (not always on the same samples).
bench_exclude_labels <- c("specimen_type", "paper_gender", "paper_Gender")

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


### Fix 6. Values that mean "no information".
bench_missing_values <- c("not reported", "unknown", "not applicable", "not available",
                          "not allowed to collect", "[not available]", "[not applicable]",
                          "[unknown]", "[not evaluated]", "not evaluated", "na", "n/a", "--", "'--")

### Fix 7. Labels that compare tumour and normal tissue; every other label is
### studied on primary tumours (TCGA sample type 01), one sample per patient.
bench_tissue_labels <- c("sample_type", "sample_type_id", "definition", "tissue_type",
                         "tumor_descriptor", "shortLetterCode")

bench_select_samples <- function(design, label) {
  cls <- tolower(trimws(design$class))
  design <- design[!is.na(cls) & cls != "" & !cls %in% bench_missing_values, ]
  if (!label %in% bench_tissue_labels) {
    design <- design[substr(design$sample, 14, 15) == "01", ]
    design <- design[!duplicated(substr(design$sample, 1, 12)), ]   # one per patient
  } else {
    design <- design[!duplicated(substr(design$sample, 1, 15)), ]   # one aliquot per sample
  }
  design
}

### Fix 8. Stratified split by patient: patients are grouped by the class (or
### classes) of their samples and each group is divided in the same proportion.
bench_patient_split <- function(samples, labels, train_fraction = 0.7, seed = 123) {
  patient <- substr(samples, 1, 12)
  group <- vapply(split(labels, patient),
                  function(x) paste(sort(unique(x)), collapse = "+"), character(1))
  flag <- make_stratified_split(unname(group), train_fraction, seed)
  flag[match(patient, names(group))]
}

save_table <- function(x, name) {
  if (length(x) == 0) return(invisible(NULL))
  tab <- do.call(rbind, x)
  ## tabs or line breaks in the text (e.g. error messages) would break the file
  txt <- vapply(tab, is.character, logical(1))
  tab[txt] <- lapply(tab[txt], function(s) gsub("[[:space:]]+", " ", s))
  write.table(tab, file.path(results_dir, name),
              sep = "\t", quote = FALSE, row.names = FALSE)
}
save_all <- function() {
  save_table(ranking_all, "cv_ranking_all_datasets.txt")
  save_table(test_all,    "test_results_top_method.txt")
  save_table(pred_all,    "test_predictions_top_method.txt")
  save_table(label_maps,  "class_label_map.txt")
  save_table(skipped,     "skipped_tasks.txt")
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
    skip_task(proj, label, "sample annotation, or repeats another label")
    next
  }

  design <- bench_select_samples(read_design_file(df), label)   # fixes 6 and 7
  if (nrow(design) == 0) { skip_task(proj, label, "no usable sample"); next }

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
  design <- design[keep, ]
  design$train <- bench_patient_split(design$sample, design$class,   # fix 8
                                      bench_params$train_fraction, bench_params$split_seed)
  v <- tryCatch(validate_inputs(counts, design, cv_folds = bench_params$cv_folds),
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
  ci <- stats::binom.test(round(m$accuracy * m$n), m$n)$conf.int   # exact 95% CI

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
    test_accuracy = m$accuracy, accuracy_ci_low = ci[1], accuracy_ci_high = ci[2],
    test_kappa = m$kappa,
    test_balanced_accuracy = m$balanced_accuracy, test_macro_f1 = m$macro_f1,
    test_nir = m$nir, majority_baseline_accuracy = mean(truth == majority),
    n_missing_predictions = m$n_missing)
  save_all()                                    # nothing is lost if a later task stops
}

edaca_parallel_stop(cl)

save_all()
writeLines(c(sprintf("%s = %s", names(bench_params)[names(bench_params) != "methods"],
                     unlist(bench_params[names(bench_params) != "methods"])),
             paste("methods =", paste(bench_params$methods, collapse = ", ")), "",
             capture.output(sessionInfo())),
           file.path(results_dir, "sessionInfo.txt"))
