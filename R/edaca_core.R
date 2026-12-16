## =============================================================================
## EDACA core pipeline
## -----------------------------------------------------------------------------
## Plain R functions used by the Shiny server AND by the benchmark scripts, so
## that the results in the paper are produced by exactly the same code.
##
## Leakage rule: every data-dependent step (gene filtering, normalisation,
## gene selection, hyperparameter tuning, model ranking) is estimated on the
## TRAINING samples only. The test samples are used once, by the chosen model.
## =============================================================================

## ---- Method lookup table (single source for UI, comparison mode, reports) ----
edaca_methods <- data.frame(
  code = c("cforest", "RRF", "svmRadial", "bagFDA", "bayesglm", "amdai",
           "sparseLDA", "lda", "spls", "hda", "nnet", "pcaNNet", "kknn",
           "avNNet", "glmnet", "ctree", "BstLm", "bstSm", "rpart", "treebag",
           "mlp", "PLDA", "PLDA2", "NBLDA", "voomDLDA", "voomDQDA", "voomNSC",
           "pam"),
  label = c("Conditional Inference Random Forest", "Regularized Random Forest",
            "Support Vector Machine (radial kernel)",
            "Bagged Flexible Discriminant Analysis",
            "Bayesian Generalized Linear Model",
            "Adaptive Mixture Discriminant Analysis",
            "Sparse Linear Discriminant Analysis",
            "Linear Discriminant Analysis", "Sparse Partial Least Squares",
            "Heteroscedastic Discriminant Analysis", "Neural Network",
            "Neural Network with PCA step", "Weighted k-Nearest Neighbors",
            "Model-Averaged Neural Network",
            "Generalized Linear Model with Elastic Net",
            "Conditional Inference Tree", "Boosted Linear Model",
            "Boosted Smoothing Spline", "CART (rpart)", "Bagged CART (treebag)",
            "Multi-Layer Perceptron",
            "Poisson Linear Discriminant Analysis",
            "Poisson LDA with Power Transformation",
            "Negative Binomial Linear Discriminant Analysis",
            "Voom-based Diagonal Linear Discriminant Analysis",
            "Voom-based Diagonal Quadratic Discriminant Analysis",
            "Voom-based Nearest Shrunken Centroids",
            "Nearest Shrunken Centroids"),
  family = c("Ensemble of trees", "Ensemble of trees", "Kernel", "Discriminant",
             "Linear", "Discriminant", "Discriminant", "Discriminant", "Linear",
             "Discriminant", "Neural network", "Neural network",
             "Instance-based", "Neural network", "Linear", "Tree", "Boosting",
             "Boosting", "Tree", "Ensemble of trees", "Neural network",
             "Count-based", "Count-based", "Count-based", "Count-based (voom)",
             "Count-based (voom)", "Count-based (voom)", "Shrunken centroids"),
  engine = c(rep("caret", 21), rep("discrete", 3), rep("voom", 3), "caret"),
  stringsAsFactors = FALSE
)

## Methods used by default in comparison mode. 'spls', 'RRF', 'hda',
## 'sparseLDA' and 'bstSm' are excluded because they are one to two orders of
## magnitude slower than the other methods (sparseLDA and bstSm with a few
## hundred genes); they remain available in single-method mode and can be
## added to the comparison by hand.
edaca_slow_methods <- c("spls", "RRF", "hda", "sparseLDA", "bstSm")
edaca_default_comparison <- setdiff(edaca_methods$code, edaca_slow_methods)

## Class labels excluded by default when present in the design file:
## "NotClassified" is the CMScaller output for samples without a confident
## CMS call (FDR > 0.05), a heterogeneous group rather than a biological subtype.
edaca_default_excluded_classes <- "NotClassified"

## Choices vector for selectInput(): names are shown, values are codes.
edaca_method_choices <- function(codes = edaca_methods$code) {
  m <- edaca_methods[match(codes, edaca_methods$code), ]
  stats::setNames(m$code, sprintf("%2d) %s", seq_len(nrow(m)), m$label))
}

## Maximum number of predictors accepted by the app.
edaca_max_genes <- 1000

## ---- Input ---------------------------------------------------------------------

## Sample identifiers are compared after replacing "-" with "." because
## read.table(check.names = TRUE) does the same to column names.
edaca_norm_id <- function(x) gsub("-", ".", as.character(x), fixed = TRUE)

## Class labels as plain names (letters, digits, "_"): some algorithms rewrite
## spaces and symbols in class names (e.g. "Stage IIA" -> "Stage.IIA"), and
## their predictions could then not be matched to the true classes.
## Two different labels never get the same name. NA stays NA.
edaca_clean_labels <- function(x) {
  x <- as.character(x)
  y <- gsub("[^A-Za-z0-9]+", "_", trimws(x))
  y <- gsub("^_+|_+$", "", y)
  y[y == ""] <- "class"
  y <- ifelse(grepl("^[A-Za-z]", y), y, paste0("X", y))
  y[is.na(x)] <- NA
  u <- unique(x[!is.na(x)])
  cu <- y[match(u, x)]
  if (anyDuplicated(cu)) {
    cu <- make.unique(cu, sep = "_")
    y[!is.na(x)] <- cu[match(x[!is.na(x)], u)]
  }
  y
}

## Label shown when an algorithm returns no usable prediction for a sample:
## it is counted as an error in every metric.
edaca_no_prediction <- "(no prediction)"

## Read a tab-delimited count matrix (genes in rows, samples in columns).
## Accepts plain text, .gz and .zip (first .txt file inside the archive).
read_counts_file <- function(path) {
  is_zip <- tryCatch(!is.null(utils::unzip(path, list = TRUE)),
                     error = function(e) FALSE, warning = function(w) FALSE)
  if (is_zip) {
    exdir <- tempfile("edaca_unzip_")
    dir.create(exdir)
    utils::unzip(path, exdir = exdir)
    txt <- list.files(exdir, pattern = "\\.txt$", full.names = TRUE,
                      recursive = TRUE)
    if (length(txt) == 0) stop("The ZIP archive contains no .txt file.")
    path <- txt[1]
  }
  con <- if (grepl("\\.gz$", path)) gzfile(path) else path
  counts <- utils::read.delim(con, header = TRUE, sep = "\t", row.names = 1,
                              check.names = FALSE)
  colnames(counts) <- edaca_norm_id(colnames(counts))
  counts
}

## Read a design file: sample IDs, class labels and, optionally, a third row
## with train ("T") / test ("F"). Without the third row 'train' is NA and the
## split must be made automatically (validate_inputs(..., split = ...)).
## Returns a data.frame with one row per sample.
read_design_file <- function(path) {
  d <- utils::read.delim(path, header = FALSE, sep = "\t", row.names = 1,
                         colClasses = "character", na.strings = c("NA", ""))
  if (nrow(d) < 2) stop("The design file must have at least two rows: sample IDs and class labels (plus T/F, unless you use the automatic split).")
  train <- if (nrow(d) >= 3) toupper(trimws(as.character(unlist(d[3, ])))) else NA_character_
  data.frame(sample = edaca_norm_id(unlist(d[1, ])),
             class  = as.character(unlist(d[2, ])),
             train  = train,
             stringsAsFactors = FALSE, row.names = NULL)
}

## Write a design in the 3-row format read by read_design_file().
write_design_file <- function(design, file) {
  cls <- if (!is.null(design$class_original)) design$class_original else design$class
  rows <- rbind(c("samples", design$sample), c("type", cls), c("train", design$train))
  utils::write.table(rows, file, sep = "\t", quote = FALSE,
                     row.names = FALSE, col.names = FALSE)
}

## ---- Validation ---------------------------------------------------------------

## Checks the two inputs and returns cleaned objects plus a human-readable
## report. Stops with an informative message on fatal problems.
## 'exclude_classes': class labels whose samples are removed before any
## analysis (e.g. "NotClassified"). The exclusion depends only on the labels,
## so it is applied before the train/test split without any leakage.
## 'split': NULL to use the T/F row of the design file, or
## list(fraction = 0.7, seed = 123) for an automatic stratified split, drawn
## after the exclusions so that the class proportions refer to the classes
## actually analysed.
validate_inputs <- function(counts, design, cv_folds = 2, exclude_classes = NULL,
                            split = NULL) {
  notes <- character(0)
  design_samples_all <- design$sample   # before any removal

  ## samples with a missing label are removed
  miss <- is.na(design$class) | design$class == ""
  if (any(miss)) {
    notes <- c(notes, sprintf("%d samples with a missing class label were removed.", sum(miss)))
    design <- design[!miss, ]
  }

  ## samples of excluded classes are removed
  excl <- design$class %in% exclude_classes
  if (any(excl)) {
    notes <- c(notes, sprintf("%d samples of the excluded class(es) %s were removed.",
                              sum(excl), paste(unique(design$class[excl]), collapse = ", ")))
    design <- design[!excl, ]
  }
  if (length(unique(design$class)) < 2) {
    stop("At least two classes are needed: check the classes you excluded.")
  }

  ## class labels as plain names (after the exclusion, which uses the labels
  ## of the design file as they are)
  original <- design$class
  design$class_original <- original
  design$class <- edaca_clean_labels(original)
  changed <- unique(original[original != design$class])
  label_map <- unique(data.frame(original = original, used = design$class,
                                 stringsAsFactors = FALSE))
  if (length(changed) > 0) {
    notes <- c(notes, sprintf("Class names rewritten with letters, digits and underscores only: %s.",
                              paste(sprintf("'%s' -> %s", changed,
                                            design$class[match(changed, original)]),
                                    collapse = "; ")))
  }
  ## training / test assignment
  if (!is.null(split)) {
    fraction <- as.numeric(split$fraction %||% 0.7)
    split_seed <- as.integer(split$seed %||% 123)
    if (!is.finite(fraction) || fraction <= 0 || fraction >= 1) {
      stop("The share of training samples must be between 0 and 1.")
    }
    design$train <- make_patient_split(design$class, sample_patient(design$sample),
                                       fraction, split_seed)
    notes <- c(notes, sprintf("Training and test samples assigned by an automatic stratified split (%.0f%% training, seed %d); the T/F row of the design file, if any, was ignored.",
                              100 * fraction, split_seed))
    n_multi <- sum(table(sample_patient(design$sample)) > 1)
    if (n_multi > 0) {
      notes <- c(notes, sprintf("%d patient(s) with more than one sample, recognised from the TCGA barcodes: all the samples of a patient were kept in the same set.",
                                n_multi))
    }
    split_info <- list(mode = "auto", fraction = fraction, seed = split_seed,
                       by_patient = n_multi > 0)
  } else {
    if (all(is.na(design$train))) {
      stop("The design file has no T/F row: choose the automatic stratified split, or add a third row with T (training) or F (test).")
    }
    split_info <- list(mode = "design")
  }
  bad_flag <- !design$train %in% c("T", "F")
  if (any(bad_flag)) {
    stop(sprintf("The third row of the design file must contain only T or F (%d invalid values).",
                 sum(bad_flag)))
  }

  ## a patient with samples in both sets makes the test set not independent:
  ## possible only with the T/F row of the design file, which is not changed
  patient <- sample_patient(design$sample)
  shared <- intersect(patient[design$train == "T"], patient[design$train == "F"])
  if (length(shared) > 0) {
    notes <- c(notes, sprintf("WARNING: %d patient(s) have samples in both the training and the test set (%s%s). The performance on the test set may be overestimated: put all the samples of a patient in the same set, or use the automatic stratified split.",
                              length(shared), paste(utils::head(shared, 5), collapse = ", "),
                              if (length(shared) > 5) ", ..." else ""))
  }

  ## sample IDs must match
  not_in_counts <- setdiff(design$sample, colnames(counts))
  if (length(not_in_counts) > 0) {
    stop(sprintf("%d samples of the design file are not in the expression file (e.g. %s).",
                 length(not_in_counts), paste(utils::head(not_in_counts, 3), collapse = ", ")))
  }
  extra <- setdiff(colnames(counts), design_samples_all)
  if (length(extra) > 0) {
    notes <- c(notes, sprintf("%d samples of the expression file are not in the design file and were ignored.",
                              length(extra)))
  }
  counts <- counts[, design$sample, drop = FALSE]

  ## counts must be non-negative integers
  counts <- as.matrix(counts)
  if (!is.numeric(counts)) stop("The expression file must contain numbers only (genes in rows, samples in columns).")
  if (anyNA(counts)) {
    na_rows <- rowSums(is.na(counts)) > 0
    counts <- counts[!na_rows, , drop = FALSE]
    notes <- c(notes, sprintf("%d genes with missing values were removed.", sum(na_rows)))
  }
  if (any(counts < 0)) stop("The expression file contains negative values: EDACA needs raw read counts.")
  if (any(counts != round(counts))) {
    counts <- round(counts)
    notes <- c(notes, "Non-integer values were rounded to the nearest integer (EDACA expects raw read counts).")
  }
  storage.mode(counts) <- "integer"

  ## both sets present, each class present in training
  if (!any(design$train == "T")) stop("No training samples (T) in the design file.")
  if (!any(design$train == "F")) stop("No test samples (F) in the design file.")
  tab <- table(class = design$class, set = factor(design$train, levels = c("T", "F")))
  n_train <- tab[, "T"]
  if (any(n_train < 2)) {
    stop(sprintf("Each class needs at least 2 training samples. Too few for: %s.",
                 paste(names(n_train)[n_train < 2], collapse = ", ")))
  }
  if (any(n_train < cv_folds)) {
    notes <- c(notes, sprintf("Classes with fewer training samples than cross-validation folds (%d): %s. Consider fewer folds.",
                              cv_folds, paste(names(n_train)[n_train < cv_folds], collapse = ", ")))
  }
  test_only <- setdiff(design$class[design$train == "F"], design$class[design$train == "T"])
  if (length(test_only) > 0) {
    stop(sprintf("Classes present only in the test set: %s.", paste(test_only, collapse = ", ")))
  }

  list(counts = counts, design = design, class_table = tab, notes = notes,
       label_map = label_map, split = split_info)
}

## Text summary of a validated dataset (shown before any model is fitted).
format_data_report <- function(v) {
  tab <- v$class_table
  lines <- c(sprintf("Genes: %d", nrow(v$counts)),
             sprintf("Samples: %d (training: %d, test: %d)", ncol(v$counts),
                     sum(tab[, "T"]), sum(tab[, "F"])),
             "Samples per class (training / test):",
             sprintf("  %s: %d / %d", rownames(tab), tab[, "T"], tab[, "F"]))
  if (length(v$notes) > 0) lines <- c(lines, "", "Notes:", paste("  -", v$notes))
  paste(lines, collapse = "\n")
}

## ---- Train/test split -----------------------------------------------------------

## Stratified random split (caret::createDataPartition): each class keeps
## about the same proportion in training and test. Used by the benchmark and
## by the app when the user chooses the automatic split.
make_stratified_split <- function(labels, train_fraction = 0.7, seed = 123) {
  set.seed(seed)
  idx <- caret::createDataPartition(factor(labels), p = train_fraction, list = FALSE)[, 1]
  ifelse(seq_along(labels) %in% idx, "T", "F")
}

## Patient of each sample, recognised from TCGA barcodes (TCGA-XX-XXXX, with
## hyphens or dots). Any other identifier is taken as a patient of its own.
sample_patient <- function(samples) {
  samples <- as.character(samples)
  tcga <- grepl("^TCGA[.-][[:alnum:]]{2}[.-][[:alnum:]]{4}([.-]|$)", samples)
  ifelse(tcga, gsub("-", ".", substr(samples, 1, 12), fixed = TRUE), samples)
}

## Stratified split that keeps all the samples of a patient in the same set.
## Patients are grouped by the class (or classes) of their samples and each
## group is divided in the same proportion, as in scripts/benchmark.R.
## Without repeated patients the result is the same as make_stratified_split().
make_patient_split <- function(labels, patient, train_fraction = 0.7, seed = 123) {
  if (!anyDuplicated(patient)) return(make_stratified_split(labels, train_fraction, seed))
  unit <- factor(patient, levels = unique(patient))
  group <- vapply(base::split(as.character(labels), unit),
                  function(x) paste(sort(unique(x)), collapse = "+"), character(1))
  flag <- make_stratified_split(unname(group), train_fraction, seed)
  flag[as.integer(unit)]
}

## ---- Preprocessing estimated on training samples only ------------------------

## Genes kept by edgeR::filterByExpr, computed on the training samples.
filter_genes_train <- function(train_counts, train_labels) {
  keep <- edgeR::filterByExpr(train_counts, group = factor(train_labels))
  names(keep)[keep]
}

## TMM-normalised log-CPM of the training samples (same transformation that
## MLSeq applies with preProcessing = "tmm-logcpm").
tmm_logcpm <- function(counts) {
  y <- edgeR::DGEList(counts = counts)
  y <- edgeR::calcNormFactors(y, method = "TMM")
  edgeR::cpm(y, log = TRUE, prior.count = 1)
}

## The n genes with the highest variance across TRAINING samples, on the
## TMM-log-CPM scale.
select_genes_variance <- function(train_counts, n) {
  v <- apply(tmm_logcpm(train_counts), 1, stats::var)
  names(sort(v, decreasing = TRUE))[seq_len(min(n, length(v)))]
}

## Match a user gene list (symbols or Ensembl IDs) to the row names of the
## count matrix. Returns the matched row names and the genes not found.
match_gene_list <- function(genes, available) {
  genes <- unique(trimws(genes[nzchar(trimws(genes))]))
  strip <- function(x) toupper(sub("\\.[0-9]+$", "", x))   # ENSG000001.15 -> ENSG000001

  ## Row names may be symbols, Ensembl IDs (with or without version), Entrez IDs
  ## or two identifiers joined by "|" (e.g. "TP53|7157"): index every part.
  first  <- sub("\\|.*$", "", available)
  second <- ifelse(grepl("|", available, fixed = TRUE), sub("^[^|]*\\|", "", available), NA)
  key_row <- c(stats::setNames(available, strip(first)),
               stats::setNames(available[!is.na(second)], strip(second[!is.na(second)])))
  key_row <- key_row[!duplicated(names(key_row))]
  row_type <- gene_id_type_simple(first)

  ## candidate identifiers for each requested gene: itself, then its Ensembl,
  ## Entrez and official symbol (from aliases) according to org.Hs.eg.db
  cand <- stats::setNames(lapply(genes, function(g) g), genes)
  if (requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
    db <- org.Hs.eg.db::org.Hs.eg.db
    map <- function(keys, keytype, column) {
      if (!length(keys)) return(list())
      tryCatch(suppressMessages(AnnotationDbi::mapIds(db, keys = keys, column = column,
                                                      keytype = keytype, multiVals = "list")),
               error = function(e) list())
    }
    is_ens <- grepl("^ENSG[0-9]+", genes); is_num <- grepl("^[0-9]+$", genes)
    sym_q <- genes[!is_ens & !is_num]
    official <- map(sym_q, "ALIAS", "SYMBOL")             # e.g. ORC6L -> ORC6
    for (g in sym_q) cand[[g]] <- unique(c(g, official[[g]]))
    all_sym <- unique(unlist(cand[sym_q]))
    ens <- if (row_type == "ensembl") map(all_sym, "SYMBOL", "ENSEMBL") else list()
    ent <- if (row_type == "entrez")  map(all_sym, "SYMBOL", "ENTREZID") else list()
    for (g in sym_q) cand[[g]] <- unique(c(cand[[g]], unlist(ens[cand[[g]]]), unlist(ent[cand[[g]]])))
    if (row_type == "symbol") {                         # Ensembl / Entrez requested, symbols in the data
      e2s <- map(sub("\\.[0-9]+$", "", genes[is_ens]), "ENSEMBL", "SYMBOL")
      n2s <- map(genes[is_num], "ENTREZID", "SYMBOL")
      for (g in genes[is_ens]) cand[[g]] <- c(g, unlist(e2s[[sub("\\.[0-9]+$", "", g)]]))
      for (g in genes[is_num]) cand[[g]] <- c(g, unlist(n2s[[g]]))
    }
  } else if (row_type != "symbol") {
    stop("Package org.Hs.eg.db is needed to convert gene symbols to the identifiers of your expression file.")
  }

  rows <- vapply(cand, function(cs) {
    hit <- key_row[strip(cs)]
    hit <- hit[!is.na(hit)]
    if (length(hit)) unname(hit[1]) else NA_character_
  }, character(1))
  list(rows = unique(rows[!is.na(rows)]), missing = genes[is.na(rows)], row_type = row_type)
}

## Identifier type of row names (also handles "SYMBOL|ID").
gene_id_type_simple <- function(ids) {
  ids <- sub("\\|.*$", "", ids)
  if (mean(grepl("^ENSG[0-9]+", ids)) > 0.5) "ensembl"
  else if (mean(grepl("^[0-9]+$", ids)) > 0.5) "entrez"
  else "symbol"
}

## Parse the comma/space separated text box of the UI.
parse_gene_text <- function(txt) {
  g <- unlist(strsplit(as.character(txt), "[,;[:space:]]+"))
  g[nzchar(g)]
}

## ---- Parallel computing ---------------------------------------------------------
## caret runs the cross-validation folds in parallel when a foreach backend is
## registered. EDACA uses all available cores minus one.
## parallelly::availableCores() respects the limits of containers and cloud
## instances (Posit, Docker, HPC schedulers), unlike parallel::detectCores(),
## which reports the cores of the physical host.

edaca_cores <- function() {
  n <- if (requireNamespace("parallelly", quietly = TRUE)) {
    parallelly::availableCores(omit = 1)
  } else {
    parallel::detectCores() - 1
  }
  max(1L, as.integer(n))
}

## Start a PSOCK cluster (works on Windows, macOS and Linux) and register it
## for foreach. With 1 core nothing is started and caret runs sequentially.
## Returns the cluster (or NULL): pass it to edaca_parallel_stop() at the end.
edaca_parallel_start <- function(n_cores = edaca_cores()) {
  n_cores <- max(1L, as.integer(n_cores))
  if (n_cores < 2 || !requireNamespace("doParallel", quietly = TRUE)) {
    foreach::registerDoSEQ()
    return(invisible(NULL))
  }
  cl <- parallel::makePSOCKcluster(n_cores)
  doParallel::registerDoParallel(cl)
  message(sprintf("EDACA: parallel cross-validation on %d cores", n_cores))
  invisible(cl)
}

edaca_parallel_stop <- function(cl) {
  if (!is.null(cl)) try(parallel::stopCluster(cl), silent = TRUE)
  foreach::registerDoSEQ()
  invisible(NULL)
}

## ---- Modelling ---------------------------------------------------------------------

## Algorithms that caret implements for two classes only: with more classes
## they can only ever predict the first two, so EDACA refuses to run them.
edaca_binary_only <- c("bayesglm", "BstLm", "bstSm")

## Normalisation of the count-based classifiers.
## PLDA, PLDA2 and NBLDA need the counts EXPECTED under the null model (size
## factor x gene total). With normalize = "TMM" MLSeq passes them the observed
## CPM instead, which cancels the differences between classes (kappa close to
## 0); "deseq" (median-of-ratios size factors) gives the correct quantity.
## The voom-based classifiers work correctly with TMM.
count_normalization <- function(method) {
  if (method_engine(method) == "discrete") "deseq" else "TMM"
}

## Extra arguments for caret::train() and trainControl(), for the algorithms
## whose default settings do not suit expression data:
##  - spls: caret tries every number of components from 1 to the number of
##    samples (hundreds of settings): limited to 1-10;
##  - rpart, RRF: with a small grid caret tries only an extreme setting (a tree
##    without splits; a regularisation that keeps almost no gene);
##  - neural networks: genes centred and scaled inside each fold, at least 3
##    values per hyperparameter, and enough weights allowed for many genes;
##  - amdai, hda: they invert gene x gene covariance matrices, impossible or
##    unstable with more genes than samples: they run on the first 10 principal
##    components, computed inside each fold.
## 'note' describes the setting for summaries and reports.
edaca_tuning <- function(method, n_genes, n_samples, n_classes, tune_length = 1) {
  len <- tune_length
  train <- list(); pre <- NULL; note <- NULL
  if (method == "spls") {
    k_max <- max(1, min(10, n_genes - 1, n_samples - 1))
    train$tuneGrid <- expand.grid(K = seq_len(k_max),
                                  eta = seq(0.1, 0.9, length.out = len), kappa = 0.5)
    note <- sprintf("from 1 to %d components were tried", k_max)
  } else if (method == "rpart") {
    len <- max(len, 5)
    note <- sprintf("%d values of the complexity parameter were tried", len)
  } else if (method == "RRF") {
    train$tuneGrid <- expand.grid(mtry = max(1, floor(sqrt(n_genes))),
                                  coefReg = c(0.8, 1), coefImp = c(0, 0.5))
    note <- "coefReg 0.8 and 1 and coefImp 0 and 0.5 were tried"
  } else if (method %in% c("nnet", "avNNet", "pcaNNet", "mlp")) {
    len <- max(len, 3)
    if (method != "pcaNNet") train$preProcess <- c("center", "scale")
    if (method != "mlp") {
      size <- 2 * len - 1
      train$MaxNWts <- (n_genes + 1) * size + (size + 1) * n_classes + n_genes * n_classes
      train$trace <- FALSE
    }
    note <- sprintf("genes were centred and scaled, and %d values of each hyperparameter were tried", len)
  } else if (method %in% c("amdai", "hda")) {
    k <- min(10, n_genes - 1)
    if (k >= 2) {
      train$preProcess <- "pca"
      pre <- list(pcaComp = k)
      note <- sprintf("the algorithm was applied to the first %d principal components of the genes", k)
    }
    if (method == "hda") len <- max(len, 2)
  }
  list(train = c(list(tuneLength = len), train), preProcOptions = pre, note = note)
}

## The note of edaca_tuning() for the result of run_edaca() or compare_methods().
edaca_tuning_note <- function(method, n_genes, n_samples, n_classes, tune_length) {
  if (method_engine(method) != "caret") return(NULL)
  edaca_tuning(method, n_genes, n_samples, n_classes, tune_length)$note
}

## caret reports a failure in every fold only as "Stopping": add the first
## warning, which holds the real cause. (With parallel computing the warnings
## of the workers may not reach the main session.)
with_real_error <- function(expr) {
  seen <- character(0)
  tryCatch(
    withCallingHandlers(expr, warning = function(w) {
      seen <<- c(seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    }),
    error = function(e) {
      msg <- conditionMessage(e)
      if (identical(msg, "Stopping")) {
        msg <- "The algorithm failed in every cross-validation fold"
        fail <- grep("fit failed|predictions failed", seen, value = TRUE)
        if (length(fail)) msg <- paste0(msg, ": ", gsub("[[:space:]]+", " ", fail[1]))
      }
      stop(msg, call. = FALSE)
    })
}

method_engine <- function(method) {
  e <- edaca_methods$engine[edaca_methods$code == method]
  if (length(e) == 0) "caret" else e
}

## Wrap a count matrix + labels into the DESeqDataSet MLSeq expects.
## A pseudocount of 1 is added (data-independent, so no leakage): it avoids
## zero geometric means in the DESeq-type normalisations of the count-based
## classifiers.
as_mlseq_input <- function(counts, labels, levels) {
  col <- S4Vectors::DataFrame(condition = factor(labels, levels = levels))
  rownames(col) <- colnames(counts)
  DESeq2::DESeqDataSetFromMatrix(countData = counts + 1L, colData = col,
                                 design = ~condition)
}

## Fit one method with MLSeq on the training set.
##  - caret learners: TMM + log-CPM (parameters stored by MLSeq and reused on
##    the test set), tuned by repeated stratified k-fold CV on Cohen's kappa;
##  - count-based learners: own normalisation (see count_normalization()),
##    tuned by MLSeq on CV accuracy.
## 'positive': the class MLSeq calls 'ref'. MLSeq does NOT use it to train or
## to predict: it is only the positive class of caret::confusionMatrix().
## It therefore matters only for two-class problems (sensitivity, specificity,
## predictive values and F1 refer to it); accuracy, kappa and balanced
## accuracy do not depend on it, and with three or more classes no metric does
## (per-class metrics are one-vs-rest).
fit_edaca_model <- function(train_dds, method, cv_folds = 4, cv_repeats = 1,
                            tune_length = 1, seed = 2128,
                            preprocessing = "tmm-logcpm", positive = NULL) {
  lev <- levels(SummarizedExperiment::colData(train_dds)$condition)
  ref <- resolve_positive(positive, lev)
  engine <- method_engine(method)
  if (length(lev) > 2 && method %in% edaca_binary_only) {
    stop(sprintf("%s works with two classes only (your data have %d).", method, length(lev)))
  }
  ## Some caret model definitions (e.g. bagFDA) call caret functions without
  ## the caret:: prefix, so caret must be attached, not only loaded.
  if (!"package:caret" %in% search()) {
    suppressPackageStartupMessages(require("caret", character.only = TRUE))
  }
  set.seed(seed)   # same seed -> same CV folds for every method
  if (engine == "discrete") {
    ctrl <- MLSeq::discreteControl(method = "repeatedcv", number = cv_folds,
                                   repeats = cv_repeats, tuneLength = tune_length)
    MLSeq::classify(data = train_dds, method = method, normalize = count_normalization(method),
                    ref = ref, control = ctrl)
  } else if (engine == "voom") {
    ctrl <- MLSeq::voomControl(method = "repeatedcv", number = cv_folds,
                               repeats = cv_repeats, tuneLength = tune_length)
    MLSeq::classify(data = train_dds, method = method, normalize = count_normalization(method),
                    ref = ref, control = ctrl)
  } else {
    tun <- edaca_tuning(method, nrow(train_dds), ncol(train_dds), length(lev), tune_length)
    ctrl_args <- list(method = "repeatedcv", number = cv_folds,
                      repeats = cv_repeats, allowParallel = TRUE)
    if (!is.null(tun$preProcOptions)) ctrl_args$preProcOptions <- tun$preProcOptions
    ctrl <- do.call(caret::trainControl, ctrl_args)
    ## caret draws the folds and one seed per resample from the main process,
    ## so with set.seed() the results are identical in sequential and parallel runs.
    with_real_error(do.call(MLSeq::classify, c(
      list(data = train_dds, method = method, preProcessing = preprocessing,
           ref = ref, control = ctrl, metric = "Kappa"),
      tun$train)))
  }
}

## Cross-validated performance of a fitted model, comparable across all
## methods: kappa and accuracy from the confusion matrix pooled over CV folds
## (stored by MLSeq for every engine). For caret learners the mean and SD of
## kappa across folds are added.
cv_performance <- function(fit) {
  cm <- MLSeq::confusionMat(fit)
  out <- data.frame(cv_kappa = unname(cm$overall["Kappa"]),
                    cv_accuracy = unname(cm$overall["Accuracy"]),
                    cv_kappa_mean = NA_real_, cv_kappa_sd = NA_real_)
  tr <- MLSeq::trained(fit)
  if (inherits(tr, "train")) {
    best <- merge(tr$bestTune, tr$results)
    out$cv_kappa_mean <- best$Kappa[1]
    out$cv_kappa_sd   <- best$KappaSD[1]
  }
  out
}

## Cross-validated kappa of a count-based classifier, computed by EDACA.
## The value MLSeq stores for these classifiers can be strongly optimistic
## (e.g. voomNSC), so EDACA draws its own stratified folds on the training
## labels, fits the method (with its own internal tuning) on the other folds,
## predicts the held-out fold and computes kappa and accuracy on the pooled
## out-of-fold predictions. A missing prediction counts as an error; a method
## that fails in every fold gets NA. The selected genes are the same in every
## fold, as in the caret cross-validation.
count_based_cv <- function(train_dds, method, cv_folds = 4, tune_length = 1,
                           seed = 2128) {
  lab <- as.character(SummarizedExperiment::colData(train_dds)$condition)
  lev <- levels(SummarizedExperiment::colData(train_dds)$condition)
  set.seed(seed)
  folds <- caret::createFolds(factor(lab, levels = lev), k = cv_folds, list = TRUE)
  pred <- rep(NA_character_, length(lab))
  for (k in seq_along(folds)) {
    out <- folds[[k]]
    inner <- train_dds[, -out]
    SummarizedExperiment::colData(inner)$condition <-
      droplevels(SummarizedExperiment::colData(inner)$condition)
    pred[out] <- tryCatch({
      fit <- fit_edaca_model(inner, method, cv_folds, 1, tune_length, seed)
      as.character(MLSeq::predictClassify(fit, train_dds[, out]))
    }, error = function(e) rep(NA_character_, length(out)))
  }
  if (all(is.na(pred))) {
    return(list(kappa = NA_real_, accuracy = NA_real_,
                error = "failed in every cross-validation fold"))
  }
  m <- edaca_metrics(lab, pred, lev)
  list(kappa = unname(m$overall["Kappa"]), accuracy = unname(m$overall["Accuracy"]),
       error = NA_character_)
}

## Cross-validated performance used everywhere in EDACA: caret's for the
## general-purpose learners, EDACA's own folds for the count-based ones
## (MLSeq's value is kept in 'cv_kappa_mlseq' for comparison).
edaca_cv_performance <- function(fit, train_dds, method, cv_folds = 4,
                                 tune_length = 1, seed = 2128) {
  out <- cv_performance(fit)
  out$cv_kappa_mlseq <- out$cv_kappa
  out$cv_source <- "caret CV"
  if (method_engine(method) %in% c("discrete", "voom")) {
    oc <- count_based_cv(train_dds, method, cv_folds, tune_length, seed)
    out$cv_kappa <- oc$kappa
    out$cv_accuracy <- oc$accuracy
    out$cv_source <- "EDACA folds"
    attr(out, "cv_error") <- oc$error
  }
  out
}

## Tuning results to display in the "training results" table.
training_table <- function(fit) {
  tr <- MLSeq::trained(fit)
  if (inherits(tr, "train")) return(tr$results)
  method <- MLSeq::method(fit)
  if (method == "voomNSC") return(as.data.frame(tr@tuningResults$results))
  if (method %in% c("PLDA", "PLDA2") && length(tr@tuningResults) > 0) {
    return(as.data.frame(tr@tuningResults$results))
  }
  data.frame(`Training accuracy (CV)` = tr@finalModel$accuracy %||% tr@finalModel$overallAccuracy,
             check.names = FALSE)
}

`%||%` <- function(a, b) if (is.null(a)) b else a

## Positive class used for the metrics: the one chosen by the user if valid,
## otherwise the first class in alphabetical order.
resolve_positive <- function(positive, levels) {
  if (!is.null(positive) && length(positive) == 1) {
    if (positive %in% levels) return(positive)
    p2 <- edaca_clean_labels(positive)
    if (p2 %in% levels) return(p2)
  }
  levels[1]
}

## Text for the summaries: the positive class means something only with two classes.
describe_positive <- function(positive, levels) {
  if (length(levels) == 2) {
    sprintf("Positive (reference) class: %s (sensitivity, specificity, predictive values and F1 refer to it)",
            resolve_positive(positive, levels))
  } else {
    sprintf("Reference class: not used (%d classes: per-class metrics are one-vs-rest; accuracy, kappa and balanced accuracy do not depend on it)",
            length(levels))
  }
}

## Confusion matrix and metrics on ALL samples: a missing prediction (NA, or a
## label that is not one of the classes) is an extra "(no prediction)" column
## of the table and counts as an error in accuracy, kappa and balanced
## accuracy. Per-class metrics are reported for the real classes only.
edaca_metrics <- function(truth, pred, levels, positive = NULL) {
  truth <- as.character(truth)
  pred <- as.character(pred)
  bad <- is.na(pred) | !pred %in% levels
  n_missing <- sum(bad)
  pred[bad] <- edaca_no_prediction
  lev <- if (n_missing > 0) c(levels, edaca_no_prediction) else levels
  p <- factor(pred, levels = lev)
  t <- factor(truth, levels = lev)
  cm <- if (length(lev) == 2) {
    caret::confusionMatrix(p, t, positive = resolve_positive(positive, levels))
  } else {
    caret::confusionMatrix(p, t)
  }
  by_class <- cm$byClass
  if (is.null(dim(by_class))) {                 # two classes: vector -> 1-row matrix
    by_class <- t(as.matrix(by_class))
    rownames(by_class) <- paste("Class:", cm$positive)
  }
  if (n_missing > 0) {
    by_class <- by_class[rownames(by_class) != paste("Class:", edaca_no_prediction), , drop = FALSE]
  }
  list(predicted = pred, confusion = cm$table, overall = cm$overall, by_class = by_class,
       balanced_accuracy = mean(by_class[, "Balanced Accuracy"], na.rm = TRUE),
       macro_f1 = mean(by_class[, "F1"], na.rm = TRUE),
       n_missing = n_missing)
}

## Test-set evaluation (called once, on the chosen model).
evaluate_test <- function(fit, test_dds, positive = NULL) {
  truth <- SummarizedExperiment::colData(test_dds)$condition
  ## predictClassify() is MLSeq's exported predict (S4 method for "MLSeq"):
  ## stats::predict() would not dispatch to it.
  pred <- tryCatch(as.character(MLSeq::predictClassify(fit, test_dds)),
                   error = function(e) rep(NA_character_, length(truth)))
  m <- edaca_metrics(truth, pred, levels(truth), positive)
  list(predictions = data.frame(sample = colnames(test_dds),
                                true_class = as.character(truth),
                                predicted_class = m$predicted,
                                stringsAsFactors = FALSE),
       confusion = m$confusion,
       overall = m$overall,
       by_class = m$by_class,
       balanced_accuracy = m$balanced_accuracy,
       macro_f1 = m$macro_f1,
       n_missing = m$n_missing)
}

## ---- Full pipeline -------------------------------------------------------------

## Preprocessing on the training set: filtering + gene selection.
## Returns the genes to use and train/test DESeqDataSets.
prepare_data <- function(v, gene_mode = c("variance", "list"), n_genes = 20,
                         gene_list = NULL) {
  gene_mode <- match.arg(gene_mode)
  is_train <- v$design$train == "T"
  train_counts <- v$counts[, is_train, drop = FALSE]
  test_counts  <- v$counts[, !is_train, drop = FALSE]
  train_labels <- v$design$class[is_train]
  test_labels  <- v$design$class[!is_train]
  lev <- sort(unique(train_labels))

  kept <- filter_genes_train(train_counts, train_labels)
  notes <- sprintf("Genes kept by filterByExpr on the training samples: %d of %d.",
                   length(kept), nrow(train_counts))

  if (gene_mode == "variance") {
    if (n_genes > edaca_max_genes) {
      stop(sprintf("Number of predictors greater than %d: please choose %d or fewer.",
                   edaca_max_genes, edaca_max_genes))
    }
    genes <- select_genes_variance(train_counts[kept, , drop = FALSE], n_genes)
  } else {
    m <- match_gene_list(gene_list, rownames(train_counts))
    if (length(m$missing) > 0) {
      notes <- c(notes, sprintf("Genes not found in the expression file: %s.",
                                paste(m$missing, collapse = ", ")))
    }
    low <- setdiff(m$rows, kept)
    if (length(low) > 0) {
      notes <- c(notes, sprintf("Genes removed as lowly expressed in the training samples: %s.",
                                paste(low, collapse = ", ")))
    }
    genes <- intersect(m$rows, kept)
    notes <- c(notes, sprintf("Genes of the list found and expressed: %d of %d.",
                              length(genes), length(unique(gene_list))))
    cap <- min(n_genes, edaca_max_genes)
    if (length(genes) > cap) {
      ## long lists (e.g. a large pathway): keep the most variable genes of the
      ## list across the TRAINING samples
      genes <- select_genes_variance(train_counts[genes, , drop = FALSE], cap)
      notes <- c(notes, sprintf("The list was longer than the maximum (%d): the %d most variable genes of the list in the training samples were kept.",
                                cap, cap))
    }
  }
  if (length(genes) < 2) {
    if (gene_mode == "list") {
      stop(sprintf(paste("Fewer than 2 usable genes. Of the %d genes of the list, %d were found in the expression file and %d of these are expressed in the training samples.",
                         "The row names of your expression file look like %s identifiers (e.g. %s).",
                         "Use a list with the same kind of identifiers, or check that org.Hs.eg.db is installed to convert them."),
                   length(unique(gene_list)), length(m$rows), length(genes), m$row_type,
                   paste(utils::head(rownames(train_counts), 3), collapse = ", ")))
    }
    stop("Fewer than 2 usable genes: check the number of predictors.")
  }

  list(genes = genes, levels = lev, notes = notes, kept = kept,
       train = as_mlseq_input(train_counts[genes, , drop = FALSE], train_labels, lev),
       test  = as_mlseq_input(test_counts[genes, , drop = FALSE], test_labels, lev))
}

## Single-method mode: fit on training, evaluate once on test.
run_edaca <- function(v, method, gene_mode = "variance", n_genes = 20,
                      gene_list = NULL, cv_folds = 4, cv_repeats = 1,
                      tune_length = 1, seed = 2128, positive = NULL,
                      gene_source = NULL) {
  prep <- prepare_data(v, gene_mode, n_genes, gene_list)
  t0 <- Sys.time()
  fit <- fit_edaca_model(prep$train, method, cv_folds, cv_repeats, tune_length, seed,
                         positive = positive)
  time_s <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  cv <- edaca_cv_performance(fit, prep$train, method, cv_folds, tune_length, seed)
  list(fit = fit, prep = prep, cv = cv,
       test = evaluate_test(fit, prep$test, positive), time_s = time_s,
       pca = tryCatch(compute_training_pca(prep), error = function(e) NULL),
       params = list(method = method, gene_mode = gene_mode,
                     n_genes = length(prep$genes), cv_folds = cv_folds,
                     cv_repeats = cv_repeats, tune_length = tune_length,
                     seed = seed, levels = prep$levels,
                     positive = resolve_positive(positive, prep$levels),
                     gene_source = gene_source, split = v$split))
}

## Comparison mode: fit every method on the same training data and folds and
## rank them by cross-validated kappa. The test set is NOT used here.
## 'progress' is an optional function(i, n, method) called after each method.
compare_methods <- function(v, methods = edaca_default_comparison,
                            gene_mode = "variance", n_genes = 20,
                            gene_list = NULL, cv_folds = 4, cv_repeats = 1,
                            tune_length = 1, seed = 2128, positive = NULL,
                            progress = NULL, gene_source = NULL) {
  prep <- prepare_data(v, gene_mode, n_genes, gene_list)
  rows <- vector("list", length(methods))
  fits <- list()
  for (i in seq_along(methods)) {
    m <- methods[i]
    t0 <- Sys.time()
    res <- tryCatch({
      fit <- fit_edaca_model(prep$train, m, cv_folds, cv_repeats, tune_length, seed,
                             positive = positive)
      fits[[m]] <- fit
      cv <- edaca_cv_performance(fit, prep$train, m, cv_folds, tune_length, seed)
      cbind(cv, error = attr(cv, "cv_error") %||% NA_character_)
    }, error = function(e) {
      data.frame(cv_kappa = NA_real_, cv_accuracy = NA_real_,
                 cv_kappa_mean = NA_real_, cv_kappa_sd = NA_real_,
                 cv_kappa_mlseq = NA_real_,
                 cv_source = if (method_engine(m) %in% c("discrete", "voom")) "EDACA folds" else "caret CV",
                 error = conditionMessage(e))
    })
    rows[[i]] <- data.frame(method = m, res,
                            time_s = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1),
                            stringsAsFactors = FALSE)
    if (is.function(progress)) progress(i, length(methods), m)
  }
  ranking <- do.call(rbind, rows)
  ranking <- ranking[order(-ranking$cv_kappa, ranking$time_s, na.last = TRUE), ]
  rownames(ranking) <- NULL
  list(ranking = ranking, fits = fits, prep = prep,
       params = list(gene_mode = gene_mode, n_genes = length(prep$genes),
                     cv_folds = cv_folds, cv_repeats = cv_repeats,
                     tune_length = tune_length, seed = seed, levels = prep$levels,
                     positive = resolve_positive(positive, prep$levels),
                     gene_source = gene_source, split = v$split))
}

## After compare_methods(): evaluate ONE chosen method on the test set,
## reusing the model already fitted on the training data.
evaluate_chosen <- function(comparison, method) {
  fit <- comparison$fits[[method]]
  if (is.null(fit)) stop(sprintf("Method %s was not fitted successfully.", method))
  test <- evaluate_test(fit, comparison$prep$test, comparison$params$positive)
  ## everything needed to describe or save this model is kept together, so that
  ## later changes of the inputs cannot mix two algorithms or two comparisons
  rk <- comparison$ranking
  c(test, list(method = method, fit = fit, prep = comparison$prep,
               params = c(comparison$params, list(method = method)),
               cv = rk[rk$method == method, , drop = FALSE]))
}

## ---- Saving a trained model and predicting new samples ---------------------------
## A saved EDACA model is an .rds file holding the MLSeq fit (which already
## contains the normalisation parameters estimated on the training samples),
## the genes it needs, the classes, all settings and the performance reached,
## so that the model can be documented and reused without the training data
## being uploaded again. Note: the MLSeq object keeps the training counts of
## the selected genes, so the file should be shared only where those data can be.

edaca_model_format <- "1.0"

package_edaca_model <- function(fit, prep, params, cv, test = NULL,
                                data_name = NA_character_, excluded_classes = NULL,
                                pca = NULL, importance = NULL) {
  if (is.null(pca)) pca <- tryCatch(compute_training_pca(prep), error = function(e) NULL)
  pkg_version <- function(p) tryCatch(as.character(utils::packageVersion(p)),
                                      error = function(e) NA_character_)
  structure(list(
    fit = fit,
    genes = prep$genes,
    gene_id_type = gene_id_type(prep$genes),
    annotation = tryCatch(annotate_genes(prep$genes), error = function(e) NULL),
    importance = importance,
    pca = pca,
    levels = prep$levels,
    positive = params$positive,
    params = params,
    cv = cv,
    test_summary = if (!is.null(test)) list(
      n = nrow(test$predictions), overall = test$overall,
      balanced_accuracy = test$balanced_accuracy, macro_f1 = test$macro_f1),
    training = list(data_name = data_name,
                    n_samples = ncol(prep$train),
                    class_counts = table(SummarizedExperiment::colData(prep$train)$condition),
                    excluded_classes = excluded_classes),
    preprocessing = switch(method_engine(params$method),
      discrete = "raw counts with DESeq median-of-ratios size factors, estimated on the training samples",
      voom = "raw counts with TMM normalisation and voom weights, estimated on the training samples",
      "TMM normalisation + log-CPM, parameters estimated on the training samples"),
    pseudocount = 1L,
    created = format(Sys.time(), "%Y-%m-%d %H:%M"),
    versions = list(R = R.version.string, MLSeq = pkg_version("MLSeq"),
                    caret = pkg_version("caret"), edgeR = pkg_version("edgeR"),
                    edaca_model_format = edaca_model_format)
  ), class = "edaca_model")
}

save_edaca_model <- function(model, file) {
  saveRDS(model, file, compress = "xz")
  invisible(file)
}

## Loads a model saved by EDACA. Only load files from sources you trust:
## an .rds file can contain arbitrary R objects.
load_edaca_model <- function(path) {
  m <- readRDS(path)
  if (!inherits(m, "edaca_model") || is.null(m$fit) || is.null(m$genes)) {
    stop("This file is not a model saved by EDACA.")
  }
  m
}

## Text card describing a saved model.
format_model_card <- function(m) {
  p <- m$params
  now <- tryCatch(as.character(utils::packageVersion("MLSeq")), error = function(e) NA)
  lines <- c(
    sprintf("Algorithm: %s", p$method),
    sprintf("Classes: %s", paste(sprintf("%s (%d)", names(m$training$class_counts),
                                         as.integer(m$training$class_counts)), collapse = ", ")),
    sprintf("Training samples: %d%s", m$training$n_samples,
            if (!is.na(m$training$data_name)) sprintf(" from '%s'", m$training$data_name) else ""),
    if (length(m$training$excluded_classes))
      sprintf("Excluded classes: %s", paste(m$training$excluded_classes, collapse = ", ")),
    sprintf("Genes required: %d (identifiers: %s, e.g. %s)", length(m$genes),
            m$gene_id_type %||% gene_id_type(m$genes), paste(utils::head(m$genes, 3), collapse = ", ")),
    sprintf("Preprocessing: %s", m$preprocessing),
    sprintf("Cross-validation: %d folds, %d repeat(s), tuning grid size %d, seed %d",
            p$cv_folds, p$cv_repeats, p$tune_length, p$seed),
    sprintf("Cross-validated kappa: %.3f", m$cv$cv_kappa),
    if (!is.null(m$test_summary))
      sprintf("Test set (%d samples): accuracy %.3f, kappa %.3f, balanced accuracy %.3f",
              m$test_summary$n, m$test_summary$overall["Accuracy"],
              m$test_summary$overall["Kappa"], m$test_summary$balanced_accuracy),
    sprintf("Saved on %s with R %s, MLSeq %s", m$created,
            sub("R version ([0-9.]+).*", "\\1", m$versions$R), m$versions$MLSeq))
  if (!is.na(now) && !identical(now, m$versions$MLSeq)) {
    lines <- c(lines, sprintf("Warning: the model was saved with MLSeq %s and is being used with MLSeq %s.",
                              m$versions$MLSeq, now))
  }
  paste(lines, collapse = "\n")
}

## Optional file with the known classes of the new samples: the first two rows
## of a design file (sample IDs, classes); a third T/F row is ignored.
read_labels_file <- function(path) {
  d <- utils::read.delim(path, header = FALSE, sep = "\t", row.names = 1,
                         colClasses = "character", na.strings = c("NA", ""))
  if (nrow(d) < 2) stop("The labels file must have at least two rows: sample IDs and classes.")
  data.frame(sample = edaca_norm_id(unlist(d[1, ])), class = as.character(unlist(d[2, ])),
             stringsAsFactors = FALSE, row.names = NULL)
}

## Predict the class of new samples with a saved model.
## 'counts': raw read counts, genes in rows (same identifiers as the training
## data), samples in columns. Returns predicted classes, class probabilities
## when the algorithm provides them, and, if 'labels' is given, the agreement
## with the known classes.
predict_edaca_model <- function(model, counts, labels = NULL) {
  counts <- as.matrix(counts)
  if (!is.numeric(counts)) stop("The expression file must contain numbers only.")
  if (any(counts < 0, na.rm = TRUE)) stop("The expression file contains negative values: EDACA needs raw read counts.")
  notes <- character(0)

  ## match the genes of the model (exact IDs first, then without version suffix)
  pos <- match(model$genes, rownames(counts))
  miss <- is.na(pos)
  if (any(miss)) {
    strip <- function(x) sub("\\.[0-9]+$", "", x)
    pos[miss] <- match(strip(model$genes[miss]), strip(rownames(counts)))
  }
  if (anyNA(pos)) {
    missing <- model$genes[is.na(pos)]
    stop(sprintf("%d of the %d genes required by the model are not in the expression file (e.g. %s). Use the same gene identifiers as the training data.",
                 length(missing), length(model$genes), paste(utils::head(missing, 5), collapse = ", ")))
  }
  mat <- counts[pos, , drop = FALSE]
  rownames(mat) <- model$genes                 # MLSeq requires the training order and names
  if (anyNA(mat)) stop("Some required genes have missing values in the expression file.")
  if (any(mat != round(mat))) {
    mat <- round(mat)
    notes <- c(notes, "Non-integer values were rounded (EDACA expects raw read counts).")
  }
  storage.mode(mat) <- "integer"

  col <- S4Vectors::DataFrame(sample = colnames(mat), row.names = colnames(mat))
  dds <- DESeq2::DESeqDataSetFromMatrix(countData = mat + model$pseudocount,
                                        colData = col, design = ~1)

  pred <- as.character(MLSeq::predictClassify(model$fit, dds))
  out <- data.frame(sample = colnames(mat), predicted_class = pred, stringsAsFactors = FALSE)

  ## class probabilities: available for the caret-based algorithms that support them
  if (inherits(MLSeq::trained(model$fit), "train")) {
    prob <- tryCatch(as.data.frame(MLSeq::predictClassify(model$fit, dds, type = "prob")),
                     error = function(e) NULL)
    if (!is.null(prob) && nrow(prob) == nrow(out)) {
      prob <- round(prob, 3)
      names(prob) <- paste0("prob_", names(prob))
      out$probability_of_predicted <- apply(prob, 1, max)
      out <- cbind(out, prob)
    }
  }
  if (!"probability_of_predicted" %in% names(out)) {
    notes <- c(notes, "This algorithm does not provide class probabilities: only the predicted class is shown.")
  }

  ## distance from the training samples on the training PCA
  proj <- NULL
  if (!is.null(model$pca)) {
    proj <- tryCatch(project_pca(model$pca, mat + model$pseudocount), error = function(e) NULL)
    if (!is.null(proj)) {
      out$distance_to_training <- round(proj$distance, 2)
      out$outside_training_range <- proj$outside
      if (any(proj$outside)) {
        notes <- c(notes, sprintf("%d sample(s) fall outside the range of the training samples (distance above the 99th percentile of the training samples): their predictions are less reliable. Check for batch effects or a different sample type.",
                                  sum(proj$outside)))
      }
    }
  }

  performance <- NULL
  if (!is.null(labels)) {
    lab <- labels$class[match(out$sample, labels$sample)]
    ## known classes written as in the original design file are accepted too
    clean <- edaca_clean_labels(lab)
    lab <- ifelse(!is.na(lab) & !lab %in% model$levels & clean %in% model$levels, clean, lab)
    out$true_class <- lab
    ok <- !is.na(lab) & lab %in% model$levels
    if (sum(!ok) > 0) {
      notes <- c(notes, sprintf("%d samples have no known class among those of the model and are not used to compute the performance.",
                                sum(!ok)))
    }
    if (sum(ok) > 0) {
      m <- edaca_metrics(lab[ok], out$predicted_class[ok], model$levels, model$positive)
      if (m$n_missing > 0) {
        notes <- c(notes, sprintf("%d sample(s) received no usable prediction and count as errors.", m$n_missing))
      }
      performance <- list(n = sum(ok), confusion = m$confusion, overall = m$overall,
                          by_class = m$by_class, balanced_accuracy = m$balanced_accuracy,
                          n_missing = m$n_missing)
    }
  }
  list(predictions = out, performance = performance, notes = notes, projection = proj)
}
