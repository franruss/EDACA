## =============================================================================
## EDACA leakage experiment (Additional file 1, Section S6)
## -----------------------------------------------------------------------------
## How much does the estimated performance rise when the rules followed by
## EDACA are broken? Four pipelines on TCGA-COAD (CMS classes), 10 splits:
##
##   pipeline   normalisation and genes from   algorithm chosen by
##   A (EDACA)  training samples               cross-validation on training
##   B          ALL samples                    cross-validation on training
##   C          training samples               performance on the TEST set
##   D (naive)  ALL samples                    performance on the TEST set
##
## A and C use the same fitted models, and so do B and D: they differ only in
## how the algorithm is chosen. Two sets of models are therefore fitted per split.
##
## Notes for the interpretation
## - C can never be lower than A, nor D lower than B, because the best test
##   result is picked on purpose: what matters is the SIZE of the difference.
## - Genes are selected by variance, without using the class labels, so the
##   effect of B may be small or zero. This is a result too.
## - In B and D the general-purpose learners get log-CPM values normalised on
##   all samples together. The count-based classifiers are normalised inside
##   MLSeq, which cannot be changed: for them only the genes come from all samples.
##
## How to run: put this file in scripts/ and use source("scripts/leakage_experiment.R")
## or the Source button of RStudio. First run it with quick_test <- TRUE.
## If it is interrupted, run it again: the splits already finished are kept.
## =============================================================================

## ---- Settings (decided before looking at any result) ----------------------------
quick_test   <- FALSE         # TRUE: 1 split and 3 algorithms, to check that it works
split_seeds  <- 1:10         # one 70/30 split per seed
n_genes      <- 300
cv_folds     <- 4
cv_repeats   <- 1
tune_length  <- 3
model_seed   <- 2128
train_share  <- 0.7
counts_file  <- "data_mrna_seq_read_counts.txt.gz"
design_file  <- "design_data_mrna_seq_read_counts.txt"
excluded     <- "NotClassified"

## ---- Root folder of the app: the folder above scripts/ --------------------------
local({
  this_file <- tryCatch(normalizePath(sys.frame(1)$ofile, winslash = "/"),
                        error = function(e) NA_character_)
  if (is.na(this_file) && requireNamespace("rstudioapi", quietly = TRUE) &&
      rstudioapi::isAvailable()) {
    p <- rstudioapi::getSourceEditorContext()$path
    if (nzchar(p) && grepl("leakage_experiment\\.R$", p)) this_file <- normalizePath(p, winslash = "/")
  }
  if (!is.na(this_file) && basename(dirname(this_file)) == "scripts") {
    setwd(dirname(dirname(this_file)))
  }
})
for (f in c("R/edaca_core.R", "R/edaca_biology.R", counts_file, design_file)) {
  if (!file.exists(f)) {
    stop("Cannot find ", f, " in ", getwd(), ". Use setwd() to move to the EDACA folder.")
  }
}
message("EDACA folder: ", normalizePath(getwd(), winslash = "/"))

suppressPackageStartupMessages({
  library(SummarizedExperiment)
  library(MLSeq)
  library(edgeR)
  library(DESeq2)
  library(caret)
})
source("R/edaca_core.R")
source("R/edaca_biology.R")
if (!exists("make_patient_split") || !exists("count_normalization")) {
  stop("R/edaca_core.R is an old version: use the one that keeps the samples of a patient together.")
}

## Default algorithms of the comparison mode, without those for two classes only.
methods <- setdiff(edaca_default_comparison, edaca_binary_only)
out_dir <- "benchmark/leakage"
if (quick_test) {
  split_seeds <- split_seeds[1]
  methods <- c("glmnet", "pam", "PLDA")
  out_dir <- "benchmark/leakage_quick_test"
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## ---- Preprocessing on ALL samples (pipelines B and D) ----------------------------
## Same steps as prepare_data(), on training and test samples together.
prepare_data_leaky <- function(v, n_genes) {
  is_train <- v$design$train == "T"
  labels <- v$design$class
  lev <- sort(unique(labels[is_train]))
  kept  <- filter_genes_train(v$counts, labels)
  genes <- select_genes_variance(v$counts[kept, , drop = FALSE], n_genes)
  sel <- v$counts[genes, , drop = FALSE]
  list(genes = genes, levels = lev, is_train = is_train,
       labels = factor(labels, levels = lev),
       logcpm = tmm_logcpm(sel + 1L),       # normalised on all samples
       train = as_mlseq_input(sel[, is_train, drop = FALSE], labels[is_train], lev),
       test  = as_mlseq_input(sel[, !is_train, drop = FALSE], labels[!is_train], lev))
}

## caret learner on a log-CPM matrix already normalised (genes x samples): the
## same call, folds and tuning grid as fit_edaca_model(), without MLSeq's
## normalisation.
fit_caret_matrix <- function(x, y, method) {
  set.seed(model_seed)
  tun <- edaca_tuning(method, nrow(x), ncol(x), nlevels(y), tune_length)
  ctrl_args <- list(method = "repeatedcv", number = cv_folds,
                    repeats = cv_repeats, allowParallel = TRUE)
  if (!is.null(tun$preProcOptions)) ctrl_args$preProcOptions <- tun$preProcOptions
  ctrl <- do.call(caret::trainControl, ctrl_args)
  with_real_error(do.call(caret::train, c(
    list(x = t(x), y = y, method = method, trControl = ctrl, metric = "Kappa"),
    tun$train)))
}

## Cross-validated kappa of a caret model, pooled over folds as MLSeq does.
pooled_kappa <- function(tr) {
  tab <- round(caret::confusionMatrix(tr, norm = "none")$table / cv_repeats, 0)
  unname(caret::confusionMatrix(as.table(tab))$overall["Kappa"])
}

## ---- One algorithm: cross-validated and test performance --------------------------
run_one <- function(prep, method, leaky) {
  t0 <- Sys.time()
  res <- tryCatch({
    if (leaky && method_engine(method) == "caret") {
      tr <- fit_caret_matrix(prep$logcpm[, prep$is_train, drop = FALSE],
                             prep$labels[prep$is_train], method)
      cv <- pooled_kappa(tr)
      truth <- prep$labels[!prep$is_train]
      pred <- tryCatch(
        as.character(stats::predict(tr, newdata = t(prep$logcpm[, !prep$is_train, drop = FALSE]))),
        error = function(e) rep(NA_character_, length(truth)))
      test <- edaca_metrics(truth, pred, prep$levels)
    } else {
      fit <- fit_edaca_model(prep$train, method, cv_folds, cv_repeats, tune_length, model_seed)
      cv <- edaca_cv_performance(fit, prep$train, method, cv_folds, tune_length, model_seed)$cv_kappa
      test <- evaluate_test(fit, prep$test)
    }
    data.frame(cv_kappa = cv,
               test_balanced_accuracy = test$balanced_accuracy,
               test_kappa = unname(test$overall["Kappa"]),
               test_accuracy = unname(test$overall["Accuracy"]),
               n_missing = test$n_missing, error = NA_character_)
  }, error = function(e) {
    data.frame(cv_kappa = NA_real_, test_balanced_accuracy = NA_real_, test_kappa = NA_real_,
               test_accuracy = NA_real_, n_missing = NA_integer_,
               error = gsub("[[:space:]]+", " ", conditionMessage(e)))
  })
  data.frame(preprocessing = if (leaky) "all samples" else "training samples",
             method = method, res,
             time_s = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1),
             stringsAsFactors = FALSE)
}

## ---- Data -----------------------------------------------------------------------------
counts <- read_counts_file(counts_file)
design <- read_design_file(design_file)
split_data <- function(seed) {
  validate_inputs(counts, design, cv_folds = cv_folds, exclude_classes = excluded,
                  split = list(fraction = train_share, seed = seed))
}

cl <- edaca_parallel_start()

## ---- Check: the direct call to caret must reproduce EDACA ------------------------------
## With the normalisation estimated on the training samples in both cases, the
## cross-validated kappa must be the same. If it is not, pipelines A and B would
## differ for other reasons than the leakage.
local({
  prep <- prepare_data(split_data(split_seeds[1]), "variance", n_genes)
  for (m in c("pam", "glmnet")) {
    a <- cv_performance(fit_edaca_model(prep$train, m, cv_folds, cv_repeats,
                                        tune_length, model_seed))$cv_kappa
    b <- pooled_kappa(fit_caret_matrix(tmm_logcpm(dds_counts(prep$train)),
                                       dds_labels(prep$train), m))
    message(sprintf("Check %s: EDACA %.4f, direct caret %.4f -> %s", m, a, b,
                    if (isTRUE(all.equal(a, b, tolerance = 1e-6))) "OK" else "DIFFERENT"))
    if (!isTRUE(all.equal(a, b, tolerance = 1e-6))) {
      edaca_parallel_stop(cl)
      stop("The two routes do not give the same result: do not use this script and report the two values.")
    }
  }
})

## ---- Run --------------------------------------------------------------------------------
write_tab <- function(x, name) {
  utils::write.table(x, file.path(out_dir, name), sep = "\t", quote = FALSE, row.names = FALSE)
}
settings <- list(n_genes = n_genes, cv_folds = cv_folds, cv_repeats = cv_repeats,
                 tune_length = tune_length, model_seed = model_seed,
                 train_share = train_share, methods = methods)

all_res <- list()
for (s in split_seeds) {
  part <- file.path(out_dir, sprintf("split_%02d.rds", s))
  old <- if (file.exists(part)) readRDS(part) else NULL
  if (!is.null(old) && identical(old$settings, settings)) {
    message("Split ", s, ": already done")
    all_res[[as.character(s)]] <- old$results
    next
  }
  t0 <- Sys.time()
  v <- split_data(s)
  clean <- prepare_data(v, "variance", n_genes)
  leaky <- prepare_data_leaky(v, n_genes)
  shared <- length(intersect(clean$genes, leaky$genes))
  message(sprintf("Split %d: %d training and %d test samples, %d of %d genes in common",
                  s, sum(v$design$train == "T"), sum(v$design$train == "F"), shared, n_genes))
  rows <- list()
  for (m in methods) {
    rows[[length(rows) + 1]] <- run_one(clean, m, leaky = FALSE)
    rows[[length(rows) + 1]] <- run_one(leaky, m, leaky = TRUE)
    message("  ", m, ": done")
  }
  res <- data.frame(split = s, n_train = sum(v$design$train == "T"),
                    n_test = sum(v$design$train == "F"), genes_in_common = shared,
                    do.call(rbind, rows), stringsAsFactors = FALSE)
  saveRDS(list(settings = settings, results = res), part)
  all_res[[as.character(s)]] <- res
  message(sprintf("Split %d finished in %.1f minutes", s,
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
edaca_parallel_stop(cl)
all_res <- do.call(rbind, all_res)
rownames(all_res) <- NULL
write_tab(all_res, "leakage_all_methods.txt")

## ---- The four pipelines -------------------------------------------------------------------
## A, B: first by cross-validated kappa (ties: the fastest, as in EDACA).
## C, D: highest balanced accuracy on the test set (ties: highest cross-validated kappa).
choose <- function(d, by) {
  if (by == "cv") {
    d <- d[!is.na(d$cv_kappa), ]
    d <- d[order(-d$cv_kappa, d$time_s), ]
  } else {
    d <- d[!is.na(d$test_balanced_accuracy), ]
    d <- d[order(-d$test_balanced_accuracy, -d$cv_kappa), ]
  }
  d[1, ]
}
pipelines <- data.frame(pipeline = c("A", "B", "C", "D"),
                        preprocessing = c("training samples", "all samples",
                                          "training samples", "all samples"),
                        by = c("cv", "cv", "test", "test"), stringsAsFactors = FALSE)
per_split <- do.call(rbind, lapply(split_seeds, function(s) {
  do.call(rbind, lapply(seq_len(nrow(pipelines)), function(i) {
    p <- pipelines[i, ]
    best <- choose(all_res[all_res$split == s & all_res$preprocessing == p$preprocessing, ], p$by)
    data.frame(split = s, pipeline = p$pipeline, method = best$method,
               cv_kappa = best$cv_kappa,
               test_balanced_accuracy = best$test_balanced_accuracy,
               test_kappa = best$test_kappa, test_accuracy = best$test_accuracy,
               stringsAsFactors = FALSE)
  }))
}))
write_tab(per_split, "leakage_per_split.txt")

## Optimism: difference from pipeline A in the same split (Table S8).
ref <- per_split[per_split$pipeline == "A", ]
summary_tab <- do.call(rbind, lapply(c("B", "C", "D"), function(p) {
  x <- per_split[per_split$pipeline == p, ]
  x <- x[match(ref$split, x$split), ]
  d  <- x$test_balanced_accuracy - ref$test_balanced_accuracy
  dk <- x$test_kappa - ref$test_kappa
  data.frame(pipeline = p, n_splits = length(d),
             median_optimism = round(stats::median(d), 4),
             min = round(min(d), 4), max = round(max(d), 4),
             splits_positive = sum(d > 1e-9),
             median_optimism_kappa = round(stats::median(dk), 4))
}))
write_tab(summary_tab, "leakage_summary.txt")

writeLines(c("Settings", paste(names(settings), vapply(settings, paste, character(1), collapse = ", "),
                               sep = ": "),
             paste("split_seeds:", paste(split_seeds, collapse = ", ")), "",
             utils::capture.output(utils::sessionInfo())),
           file.path(out_dir, "sessionInfo.txt"))

cat("\nOptimism in test balanced accuracy, compared with pipeline A:\n")
print(summary_tab, row.names = FALSE)
failed <- all_res[!is.na(all_res$error), c("split", "preprocessing", "method", "error")]
if (nrow(failed) > 0) {
  cat("\nAlgorithms that failed:\n")
  print(failed, row.names = FALSE)
}
cat("\nFiles written in", normalizePath(out_dir, winslash = "/"), "\n")
if (quick_test) {
  cat("\nQuick test finished. Set quick_test <- FALSE at the top of the script for the real experiment.\n")
}
