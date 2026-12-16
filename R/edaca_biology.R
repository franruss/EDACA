## =============================================================================
## EDACA: biological interpretation of a trained model
## -----------------------------------------------------------------------------
## Gene importance, gene annotation, pathway enrichment, sample maps (PCA,
## heatmap), out-of-distribution check for new samples and the HTML report.
## Everything is computed on the TRAINING samples, except the projections of
## test or new samples, which reuse the training parameters.
## =============================================================================

## ---- Expression scale used for plots and univariate statistics ----------------
## log2 CPM computed on the selected genes, sample by sample (no parameter is
## shared across samples, so new samples are transformed exactly like the
## training ones). Input: counts already carrying the pseudocount.
edaca_vis_logcpm <- function(counts) {
  counts <- as.matrix(counts)
  log2(t(t(counts) / colSums(counts)) * 1e6 + 1)
}

dds_counts <- function(dds) SummarizedExperiment::assay(dds)
dds_labels <- function(dds) SummarizedExperiment::colData(dds)$condition

## ---- Gene annotation -------------------------------------------------------------

## Kind of identifiers in the row names of a count matrix.
gene_id_type <- function(ids) {
  if (mean(grepl("^ENSG[0-9]+", ids)) > 0.5) "ensembl"
  else if (mean(grepl("^[0-9]+$", ids)) > 0.5) "entrez"
  else "symbol"
}

## Gene symbols and links for a vector of identifiers.
annotate_genes <- function(ids) {
  type <- gene_id_type(ids)
  stripped <- sub("\\.[0-9]+$", "", ids)
  symbol <- if (type == "symbol") ids else rep(NA_character_, length(ids))
  if (type != "symbol" && requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
    keytype <- if (type == "ensembl") "ENSEMBL" else "ENTREZID"
    sym <- tryCatch(suppressMessages(AnnotationDbi::mapIds(
      org.Hs.eg.db::org.Hs.eg.db, keys = unique(stripped), column = "SYMBOL",
      keytype = keytype, multiVals = "first")), error = function(e) NULL)
    if (!is.null(sym)) symbol <- unname(sym[stripped])
  }
  label <- ifelse(is.na(symbol), ids, symbol)
  link <- ifelse(!is.na(symbol),
                 sprintf("https://www.genecards.org/cgi-bin/carddisp.pl?gene=%s", symbol),
                 ifelse(type == "ensembl",
                        sprintf("https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=%s", stripped),
                        NA_character_))
  data.frame(gene_id = ids, symbol = symbol, label = label, link = link,
             stringsAsFactors = FALSE)
}

## ---- Gene importance -------------------------------------------------------------

## Univariate importance: ANOVA F statistic of each gene across the classes,
## on the training samples (vectorised).
anova_f <- function(x, y) {        # x: genes x samples, y: factor
  y <- droplevels(factor(y))
  K <- nlevels(y); N <- length(y)
  grand <- rowMeans(x)
  ssb <- 0; ssw <- 0
  for (k in levels(y)) {
    xk <- x[, y == k, drop = FALSE]
    mk <- rowMeans(xk)
    ssb <- ssb + ncol(xk) * (mk - grand)^2
    ssw <- ssw + rowSums((xk - mk)^2)
  }
  f <- (ssb / (K - 1)) / (ssw / (N - K))
  f[!is.finite(f)] <- 0
  f
}

## Importance of each selected gene for a result of run_edaca().
## method = "model": caret's varImp (model-specific when the algorithm has one,
##   otherwise a per-class ROC filter computed by caret); falls back to the
##   univariate measure for the count-based algorithms or if it fails.
## method = "univariate": ANOVA F across classes (fast, any algorithm).
## Importance is scaled to 0-100. Mean log-CPM per class is added so that the
## direction of each gene is visible.
gene_importance <- function(res, method = c("model", "univariate")) {
  method <- match.arg(method)
  genes <- res$prep$genes
  x <- edaca_vis_logcpm(dds_counts(res$prep$train))
  y <- dds_labels(res$prep$train)
  score <- NULL; how <- NULL

  if (method == "model") {
    tr <- tryCatch(MLSeq::trained(res$fit), error = function(e) NULL)
    if (inherits(tr, "train")) {
      vi <- tryCatch(caret::varImp(tr, scale = TRUE)$importance, error = function(e) NULL)
      if (!is.null(vi) && nrow(vi) > 0) {
        s <- if ("Overall" %in% names(vi)) vi$Overall else apply(vi, 1, max, na.rm = TRUE)
        nm <- gsub("`", "", rownames(vi))
        idx <- match(nm, genes)
        idx[is.na(idx)] <- match(nm[is.na(idx)], make.names(genes))
        score <- stats::setNames(rep(0, length(genes)), genes)
        score[genes[idx[!is.na(idx)]]] <- s[!is.na(idx)]
        how <- sprintf("model-based importance of %s (caret varImp)", res$params$method)
      }
    }
  }
  if (is.null(score)) {
    score <- anova_f(x, y)
    how <- if (method == "model") {
      "univariate ANOVA F on the training samples (no model-based importance for this algorithm)"
    } else "univariate ANOVA F on the training samples"
  }
  rng <- range(score, na.rm = TRUE)
  scaled <- if (diff(rng) > 0) 100 * (score - rng[1]) / diff(rng) else rep(0, length(score))

  means <- sapply(levels(y), function(k) rowMeans(x[, y == k, drop = FALSE]))
  means <- matrix(means, nrow = nrow(x), dimnames = list(rownames(x), levels(y)))
  ann <- annotate_genes(genes)
  tab <- data.frame(rank = NA_integer_, ann[, c("gene_id", "symbol", "label", "link")],
                    importance = round(scaled[genes], 2),
                    highest_in = levels(y)[max.col(means[genes, , drop = FALSE], ties.method = "first")],
                    round(means[genes, , drop = FALSE], 2),
                    check.names = FALSE, stringsAsFactors = FALSE)
  names(tab)[(ncol(tab) - nlevels(y) + 1):ncol(tab)] <- paste0("mean_logCPM_", levels(y))
  tab <- tab[order(-tab$importance), ]
  tab$rank <- seq_len(nrow(tab))
  rownames(tab) <- NULL
  attr(tab, "method") <- how
  tab
}

## Long table of log-CPM values of one gene, for the box plot by class.
gene_expression_by_class <- function(res, gene_id) {
  tr <- edaca_vis_logcpm(dds_counts(res$prep$train))
  te <- edaca_vis_logcpm(dds_counts(res$prep$test))
  rbind(data.frame(sample = colnames(tr), set = "training", class = as.character(dds_labels(res$prep$train)),
                   logCPM = tr[gene_id, ], stringsAsFactors = FALSE),
        data.frame(sample = colnames(te), set = "test", class = as.character(dds_labels(res$prep$test)),
                   logCPM = te[gene_id, ], stringsAsFactors = FALSE))
}

## ---- Pathway enrichment ----------------------------------------------------------

.edaca_gene_set_cache <- new.env()

## MSigDB collections through msigdbr: "H" (Hallmark), "REACTOME" (C2 Reactome
## pathways), "GOBP" (C5 GO biological processes) or "CGP" (C2 chemical and
## genetic perturbations, e.g. published tumour-subtype signatures).
## Returns a data.frame with columns gs_name, gene_symbol, ensembl_gene.
edaca_collections <- c("MSigDB Hallmark" = "H", "Reactome pathways" = "REACTOME",
                       "GO biological processes" = "GOBP",
                       "Curated signatures (C2 CGP)" = "CGP")

load_gene_sets <- function(collection = c("H", "REACTOME", "GOBP", "CGP")) {
  collection <- match.arg(collection)
  if (!is.null(.edaca_gene_set_cache[[collection]])) return(.edaca_gene_set_cache[[collection]])
  if (!requireNamespace("msigdbr", quietly = TRUE)) {
    stop("Gene sets (predefined lists, MSigDB search, enrichment) need the package msigdbr: install.packages(\"msigdbr\").")
  }
  spec <- switch(collection,
                 H = list("H", NULL), REACTOME = list("C2", "CP:REACTOME"),
                 GOBP = list("C5", "GO:BP"), CGP = list("C2", "CGP"))
  get <- function(new_api) {
    args <- list(species = "Homo sapiens")
    if (new_api) { args$collection <- spec[[1]]; args$subcollection <- spec[[2]] }
    else { args$category <- spec[[1]]; args$subcategory <- spec[[2]] }
    do.call(msigdbr::msigdbr, args)
  }
  df <- tryCatch(get(TRUE), error = function(e) tryCatch(get(FALSE), error = function(e2) {
    stop("Could not load the gene sets from msigdbr (", conditionMessage(e2),
         "). With msigdbr 10 or later, collections other than Hallmark need the package msigdbdf: ",
         "install.packages(\"msigdbdf\", repos = \"https://igordot.r-universe.dev\").")
  }))
  df <- as.data.frame(df)
  pick <- function(cands) { k <- intersect(cands, names(df)); if (length(k)) df[[k[1]]] else NA_character_ }
  out <- unique(data.frame(gs_name = df$gs_name,
                           gene_symbol = pick(c("gene_symbol", "db_gene_symbol")),
                           ensembl_gene = pick(c("ensembl_gene", "db_ensembl_gene")),
                           entrez_gene = as.character(pick(c("ncbi_gene", "entrez_gene", "db_ncbi_gene"))),
                           stringsAsFactors = FALSE))
  .edaca_gene_set_cache[[collection]] <- out
  out
}

## Over-representation (hypergeometric test, BH correction) of the most
## important genes among the genes expressed in the training samples.
## 'gene_sets': output of load_gene_sets(); ids: same type as the count matrix.
enrichment_test <- function(query_ids, universe_ids, gene_sets,
                            min_size = 10, max_size = 500) {
  type <- gene_id_type(universe_ids)
  strip <- function(x) sub("\\.[0-9]+$", "", x)
  if (type == "ensembl") {
    key_q <- strip(query_ids); key_u <- strip(universe_ids); key_s <- gene_sets$ensembl_gene
  } else if (type == "symbol") {
    key_q <- toupper(query_ids); key_u <- toupper(universe_ids); key_s <- toupper(gene_sets$gene_symbol)
  } else if (type == "entrez" && !is.null(gene_sets$entrez_gene)) {
    key_q <- query_ids; key_u <- universe_ids; key_s <- gene_sets$entrez_gene
  } else {
    stop("Enrichment needs gene symbols, Ensembl or Entrez IDs as row names of the expression file.")
  }
  universe <- unique(key_u)
  query <- intersect(unique(key_q), universe)
  sets <- split(key_s, gene_sets$gs_name)
  sets <- lapply(sets, function(s) intersect(unique(s), universe))
  size <- lengths(sets)
  sets <- sets[size >= min_size & size <= max_size]
  if (length(sets) == 0 || length(query) == 0) return(data.frame())

  sym_of <- stats::setNames(gene_sets$gene_symbol,
                            switch(type, ensembl = gene_sets$ensembl_gene,
                                   entrez = gene_sets$entrez_gene, toupper(gene_sets$gene_symbol)))
  N <- length(universe); n <- length(query)
  res <- lapply(names(sets), function(nm) {
    s <- sets[[nm]]; hit <- intersect(query, s); k <- length(hit); M <- length(s)
    data.frame(gene_set = nm, set_size = M, overlap = k,
               expected = round(n * M / N, 2),
               fold_enrichment = round(if (M > 0) (k / n) / (M / N) else NA, 2),
               p_value = stats::phyper(k - 1, M, N - M, n, lower.tail = FALSE),
               genes = paste(sort(unique(stats::na.omit(sym_of[hit]))), collapse = ", "),
               stringsAsFactors = FALSE)
  })
  res <- do.call(rbind, res)
  res$FDR <- stats::p.adjust(res$p_value, "BH")
  res <- res[res$overlap >= 2, ]
  res <- res[order(res$p_value), ]
  res$p_value <- signif(res$p_value, 3); res$FDR <- signif(res$FDR, 3)
  rownames(res) <- NULL
  attr(res, "sizes") <- c(query = n, universe = N)
  res
}

## ---- Sample map: PCA on the training samples -----------------------------------

## PCA of the training samples on the selected genes (log-CPM, centred and
## scaled). Also returns what is needed to project other samples and to judge
## whether they fall inside the range of the training data: the Mahalanobis
## distance on the first k components, with the 99th percentile of the
## training distances as threshold.
compute_training_pca <- function(prep, k = 5) {
  x <- t(edaca_vis_logcpm(dds_counts(prep$train)))           # samples x genes
  keep <- apply(x, 2, stats::sd) > 0
  x <- x[, keep, drop = FALSE]
  p <- stats::prcomp(x, center = TRUE, scale. = TRUE)
  k <- min(k, ncol(p$x))
  d2 <- rowSums(sweep(p$x[, 1:k, drop = FALSE], 2, p$sdev[1:k], "/")^2)
  list(genes = colnames(x), center = p$center, scale = p$scale,
       rotation = p$rotation[, 1:max(k, 2), drop = FALSE], sdev = p$sdev,
       var_explained = p$sdev^2 / sum(p$sdev^2), k = k,
       train_scores = p$x[, 1:max(k, 2), drop = FALSE],
       train_class = as.character(dds_labels(prep$train)),
       threshold = unname(stats::quantile(d2, 0.99)))
}

## Project samples (counts with pseudocount, genes x samples) on a training PCA.
project_pca <- function(pca, counts) {
  x <- t(edaca_vis_logcpm(counts))
  miss <- setdiff(pca$genes, colnames(x))
  if (length(miss)) stop(sprintf("%d genes of the PCA are missing.", length(miss)))
  x <- scale(x[, pca$genes, drop = FALSE], center = pca$center, scale = pca$scale)
  scores <- x %*% pca$rotation
  d2 <- rowSums(sweep(scores[, 1:pca$k, drop = FALSE], 2, pca$sdev[1:pca$k], "/")^2)
  list(scores = scores, distance = sqrt(d2), outside = d2 > pca$threshold)
}

## ---- Heatmap -------------------------------------------------------------------------

## z-scored log-CPM of the top genes, samples ordered by class (training then
## test within each class).
heatmap_matrix <- function(res, genes) {
  tr <- edaca_vis_logcpm(dds_counts(res$prep$train))[genes, , drop = FALSE]
  te <- edaca_vis_logcpm(dds_counts(res$prep$test))[genes, , drop = FALSE]
  m <- cbind(tr, te)
  info <- data.frame(sample = colnames(m),
                     class = c(as.character(dds_labels(res$prep$train)), as.character(dds_labels(res$prep$test))),
                     set = rep(c("training", "test"), c(ncol(tr), ncol(te))), stringsAsFactors = FALSE)
  ord <- order(info$class, info$set != "training")
  z <- t(scale(t(m)))
  z[!is.finite(z)] <- 0
  z <- pmax(pmin(z, 3), -3)                     # cap for readable colours
  list(z = z[, ord, drop = FALSE], info = info[ord, ])
}

## ---- Plain-language summary ------------------------------------------------------

## Landis & Koch (1977) scale for kappa.
kappa_label <- function(k) {
  if (is.na(k)) return("not available")
  as.character(cut(k, c(-Inf, 0, 0.2, 0.4, 0.6, 0.8, Inf), right = TRUE,
                   labels = c("poor", "slight", "fair", "moderate", "substantial", "almost perfect")))
}

## A few sentences describing the result of run_edaca() for a non-specialist.
plain_summary <- function(res) {
  p <- res$params; t <- res$test; o <- t$overall
  pred <- t$predictions
  n <- nrow(pred); right <- sum(pred$true_class == pred$predicted_class)
  ba <- t$by_class[, "Balanced Accuracy"]
  names(ba) <- sub("^Class: ", "", rownames(t$by_class))
  best <- names(which.max(ba)); worst <- names(which.min(ba))
  conf <- unclass(t$confusion)                       # rows predicted, cols true
  off <- conf[, worst]; off[worst] <- 0
  confused_with <- if (sum(off) > 0) names(which.max(off)) else NA
  genes_txt <- if (p$gene_mode == "variance") {
    sprintf("the %d genes with the highest variance in the training samples", p$n_genes)
  } else if (!is.null(p$gene_source)) sprintf("%d genes from: %s", p$n_genes, p$gene_source)
  else sprintf("%d genes from your list", p$n_genes)
  c(sprintf("EDACA trained the algorithm %s on %d training samples (%d classes), using %s.",
            p$method, ncol(res$prep$train), length(p$levels), genes_txt),
    sprintf("In cross-validation on the training samples, the agreement between predicted and true classes beyond chance (Cohen's kappa) was %.2f, which is considered %s.",
            res$cv$cv_kappa, kappa_label(res$cv$cv_kappa)),
    sprintf("On the %d test samples, never used during training, the model classified %d correctly (%.1f%%, 95%% CI %.1f-%.1f%%). Always predicting the most frequent class would have given %.1f%%.",
            n, right, 100 * o["Accuracy"], 100 * o["AccuracyLower"], 100 * o["AccuracyUpper"], 100 * o["AccuracyNull"]),
    sprintf("Kappa on the test samples: %.2f (%s); balanced accuracy: %.2f.",
            o["Kappa"], kappa_label(o["Kappa"]), t$balanced_accuracy),
    sprintf("Best recognised class: %s (balanced accuracy %.2f). Most difficult class: %s (%.2f)%s.",
            best, ba[best], worst, ba[worst],
            if (!is.na(confused_with)) sprintf(", most often predicted as %s", confused_with) else ""),
    if (abs(res$cv$cv_kappa - o["Kappa"]) > 0.15)
      "Note: kappa differs by more than 0.15 between cross-validation and test set. With a small test set this can happen by chance; otherwise check that training and test samples are comparable (for example with a stratified split).")
}

edaca_glossary <- c(
  "Accuracy: fraction of samples classified correctly.",
  "No-information rate: accuracy obtained by always predicting the most frequent class; a useful model must beat it.",
  "Cohen's kappa: agreement between predicted and true classes corrected for the agreement expected by chance (0 = chance, 1 = perfect). Scale of Landis & Koch: 0.41-0.60 moderate, 0.61-0.80 substantial, above 0.80 almost perfect.",
  "Balanced accuracy (per class): mean of sensitivity and specificity; overall, the mean over classes. Not inflated by unbalanced classes.",
  "Sensitivity (recall): fraction of the samples of a class that the model recognises.",
  "Specificity: fraction of the samples of the other classes that the model does not assign to this class.",
  "Precision (positive predictive value): fraction of the samples assigned to a class that really belong to it.",
  "F1: harmonic mean of precision and sensitivity.",
  "Cross-validation: the training samples are split into folds; each fold is predicted by a model trained on the others. It is used to choose the hyperparameters and to rank the algorithms without touching the test samples."
)

## ---- HTML report -----------------------------------------------------------------

html_table <- function(df, digits = 3) {
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  fmt <- function(v) if (is.numeric(v)) format(round(v, digits), nsmall = 0, trim = TRUE) else htmltools::htmlEscape(as.character(v))
  head <- paste0("<tr>", paste0("<th>", htmltools::htmlEscape(names(df)), "</th>", collapse = ""), "</tr>")
  body <- ""
  if (nrow(df)) {
    cells <- as.data.frame(lapply(df, fmt), stringsAsFactors = FALSE)
    body <- paste0(apply(cells, 1, function(r) paste0("<tr>", paste0("<td>", r, "</td>", collapse = ""), "</tr>")),
                   collapse = "\n")
  }
  paste0("<table>", head, body, "</table>")
}

png_base64 <- function(expr, width = 900, height = 600) {
  f <- tempfile(fileext = ".png")
  grDevices::png(f, width = width, height = height, res = 120)
  tryCatch(force(expr), finally = grDevices::dev.off())
  sprintf('<img src="data:image/png;base64,%s" style="max-width:100%%"/>',
          jsonlite::base64_enc(readBin(f, "raw", file.info(f)$size)))
}

## Methods paragraph ready to adapt for a paper.
methods_text <- function(res, data_report_lines = NULL) {
  p <- res$params
  pkg <- function(x) tryCatch(as.character(utils::packageVersion(x)), error = function(e) "NA")
  txt <- sprintf(paste(
    "Classification was performed with EDACA using MLSeq %s and caret %s in R %s.",
    "Samples were split into a training set (%d samples) and a test set (%d samples) %s.",
    "On the training samples only, genes with low expression were removed with edgeR::filterByExpr and %s were retained.",
    "Counts were normalised with the TMM method and transformed to log-CPM, with parameters estimated on the training samples and applied to the test samples.",
    "The algorithm %s was tuned by %d-fold cross-validation repeated %d time(s) on the training samples, trying %d values for each hyperparameter and selecting the setting with the highest Cohen's kappa (random seed %d).",
    "The final model was evaluated once on the test samples."),
    pkg("MLSeq"), pkg("caret"), paste(R.version$major, R.version$minor, sep = "."),
    ncol(res$prep$train), ncol(res$prep$test),
    if (identical(p$split$mode, "auto"))
      sprintf("by a stratified random split that keeps the class proportions (caret::createDataPartition, %.0f%% training, seed %d)",
              100 * p$split$fraction, p$split$seed)
    else "as specified in the design file",
    if (p$gene_mode == "variance") sprintf("the %d genes with the highest variance across the training samples", p$n_genes)
    else if (!is.null(p$gene_source)) sprintf("%d genes from %s", p$n_genes, p$gene_source)
    else sprintf("%d genes from a user-supplied list", p$n_genes),
    p$method, p$cv_folds, p$cv_repeats, p$tune_length, p$seed)
  if (method_engine(p$method) %in% c("discrete", "voom")) {
    txt <- sub("Counts were normalised with the TMM method and transformed to log-CPM, with parameters estimated on the training samples and applied to the test samples.",
               sprintf("The raw counts of the selected genes (plus a pseudocount of 1) were normalised with the %s inside MLSeq.",
                       if (count_normalization(p$method) == "deseq") "DESeq median-of-ratios method" else "TMM method"),
               txt, fixed = TRUE)
    txt <- sub("selecting the setting with the highest Cohen's kappa",
               "selecting the setting with the highest accuracy as implemented in MLSeq; the cross-validated kappa reported was computed from out-of-fold predictions on separate stratified folds",
               txt, fixed = TRUE)
  }
  note <- edaca_tuning_note(p$method, p$n_genes, ncol(res$prep$train), length(p$levels), p$tune_length)
  if (!is.null(note)) txt <- paste0(txt, sprintf(" For %s, %s.", p$method, note))
  txt
}

## Self-contained HTML report of a run_edaca() result (no pandoc needed).
build_html_report <- function(res, data_report = "", importance = NULL, enrichment = NULL) {
  p <- res$params; t <- res$test
  pca <- res$pca %||% compute_training_pca(res$prep)
  te_proj <- tryCatch(project_pca(pca, dds_counts(res$prep$test)), error = function(e) NULL)
  cls <- sort(unique(pca$train_class))
  cols <- grDevices::hcl.colors(length(cls), "Dark 3")
  pca_img <- png_base64({
    graphics::par(mar = c(4, 4, 2, 8), xpd = TRUE)
    graphics::plot(pca$train_scores[, 1], pca$train_scores[, 2], pch = 16,
                   col = cols[match(pca$train_class, cls)],
                   xlab = sprintf("PC1 (%.1f%%)", 100 * pca$var_explained[1]),
                   ylab = sprintf("PC2 (%.1f%%)", 100 * pca$var_explained[2]),
                   main = "Samples on the first two principal components")
    if (!is.null(te_proj)) graphics::points(te_proj$scores[, 1], te_proj$scores[, 2], pch = 2,
                                            col = cols[match(as.character(dds_labels(res$prep$test)), cls)])
    graphics::legend("topright", inset = c(-0.28, 0), legend = c(cls, "training", "test"),
                     col = c(cols, "grey30", "grey30"), pch = c(rep(15, length(cls)), 16, 2), bty = "n")
  })
  imp_html <- ""
  if (!is.null(importance)) {
    top <- utils::head(importance, 20)
    imp_img <- png_base64({
      graphics::par(mar = c(4, 9, 2, 1))
      graphics::barplot(rev(top$importance), names.arg = rev(top$label), horiz = TRUE, las = 1,
                        col = "#2f6f7e", xlab = "Importance (0-100)", main = "Top 20 genes")
    }, height = 700)
    imp_html <- paste0("<h2>Most important genes</h2><p>", htmltools::htmlEscape(attr(importance, "method")), "</p>",
                       imp_img, html_table(utils::head(importance[, setdiff(names(importance), c("link", "label"))], 30)))
  }
  enr_html <- ""
  if (!is.null(enrichment) && nrow(enrichment)) {
    enr_html <- paste0("<h2>Pathway enrichment of the most important genes</h2><p>",
                       htmltools::htmlEscape(attr(enrichment, "description") %||% ""), "</p>",
                       html_table(utils::head(enrichment, 20)))
  }
  css <- "body{font-family:Helvetica,Arial,sans-serif;max-width:1000px;margin:auto;padding:20px;color:#222}
          table{border-collapse:collapse;margin:10px 0;font-size:13px}td,th{border:1px solid #ccc;padding:4px 8px;text-align:left}
          th{background:#e6eff1}pre{background:#f6f6f6;padding:10px;white-space:pre-wrap}h1{color:#1f3a4d}"
  conf <- as.data.frame.matrix(unclass(t$confusion))
  conf <- cbind(Predicted = rownames(conf), conf)
  paste0(
    "<!DOCTYPE html><html><head><meta charset='utf-8'><title>EDACA report</title><style>", css, "</style></head><body>",
    "<h1>EDACA report</h1><p>Generated on ", format(Sys.time(), "%Y-%m-%d %H:%M"), "</p>",
    "<h2>Summary</h2><p>", paste(htmltools::htmlEscape(plain_summary(res)), collapse = "</p><p>"), "</p>",
    "<h2>Data</h2><pre>", htmltools::htmlEscape(data_report), "</pre>",
    "<h2>Settings</h2>", html_table(data.frame(
      setting = c("Algorithm", "Predictors", "Cross-validation folds", "Repeats", "Tuning grid size", "Random seed", "Tuning metric"),
      value = c(p$method, sprintf("%d (%s)", p$n_genes, p$gene_mode), p$cv_folds, p$cv_repeats, p$tune_length, p$seed, "Cohen's kappa"))),
    "<h2>Performance</h2>", html_table(data.frame(
      metric = c("CV kappa (training)", "Test accuracy", "Test accuracy 95% CI", "No-information rate", "Test kappa", "Test balanced accuracy", "Test macro F1"),
      value = c(sprintf("%.3f", res$cv$cv_kappa), sprintf("%.3f", t$overall["Accuracy"]),
                sprintf("%.3f-%.3f", t$overall["AccuracyLower"], t$overall["AccuracyUpper"]),
                sprintf("%.3f", t$overall["AccuracyNull"]), sprintf("%.3f", t$overall["Kappa"]),
                sprintf("%.3f", t$balanced_accuracy), sprintf("%.3f", t$macro_f1)))),
    "<h3>Confusion matrix (rows: predicted, columns: true)</h3>", html_table(conf, 0),
    "<h3>Results per class</h3>", html_table(cbind(class = rownames(t$by_class), as.data.frame(t$by_class))),
    "<h2>Sample map</h2>", pca_img,
    imp_html, enr_html,
    "<h2>Methods (draft)</h2><p>", htmltools::htmlEscape(methods_text(res)), "</p>",
    "<h2>Glossary</h2><ul>", paste0("<li>", htmltools::htmlEscape(edaca_glossary), "</li>", collapse = ""), "</ul>",
    "<h2>Software</h2><pre>", htmltools::htmlEscape(paste(utils::capture.output(utils::sessionInfo()), collapse = "\n")), "</pre>",
    "</body></html>")
}


## ---- Predefined gene lists and MSigDB search -------------------------------------
## Each predefined list is defined by published gene sets (resolved by name in
## MSigDB when used) or, for PAM50, by the published gene list.

pam50_genes <- c(   # Parker et al., J Clin Oncol 2009
  "ACTR3B", "ANLN", "BAG1", "BCL2", "BIRC5", "BLVRA", "CCNB1", "CCNE1", "CDC20", "CDC6",
  "CDH3", "CENPF", "CEP55", "CXXC5", "EGFR", "ERBB2", "ESR1", "EXO1", "FGFR4", "FOXA1",
  "FOXC1", "GPR160", "GRB7", "KIF2C", "KRT14", "KRT17", "KRT5", "MAPT", "MDM2", "MELK",
  "MIA", "MKI67", "MLPH", "MMP11", "MYBL2", "MYC", "NAT1", "NDC80", "NUF2", "ORC6",
  "PGR", "PHGDH", "PTTG1", "RRM2", "SFRP1", "SLC39A6", "TMEM45B", "TYMS", "UBE2C", "UBE2T")

edaca_gene_presets <- list(
  PAM50 = list(label = "PAM50 breast cancer subtype signature (50 genes)",
               genes = pam50_genes,
               source = "Parker JS et al., J Clin Oncol 2009"),
  MESENCHYMAL = list(label = "Mesenchymal genes (epithelial-mesenchymal transition)",
                     sets = "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
                     source = "MSigDB Hallmark"),
  PROLIFERATION = list(label = "Proliferation and cell cycle",
                       sets = c("HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT"),
                       source = "MSigDB Hallmark"),
  HER2 = list(label = "HER2 (ERBB2) signalling pathway",
              sets = "REACTOME_SIGNALING_BY_ERBB2",
              source = "Reactome R-HSA-1227986, via MSigDB"),
  BASAL = list(label = "Basal-like breast cancer genes",
               sets = "SMID_BREAST_CANCER_BASAL_UP",
               source = "Smid M et al., Cancer Res 2008, via MSigDB C2"),
  HORMONE = list(label = "Hormone receptor response (estrogen and androgen)",
                 sets = c("HALLMARK_ESTROGEN_RESPONSE_EARLY", "HALLMARK_ESTROGEN_RESPONSE_LATE",
                          "HALLMARK_ANDROGEN_RESPONSE"),
                 source = "MSigDB Hallmark"),
  GOLGI_GLYCO = list(label = "Protein glycosylation in the Golgi",
                     sets = "GOBP_PROTEIN_GLYCOSYLATION_IN_GOLGI",
                     source = "Gene Ontology GO:0033578, via MSigDB C5")
)

edaca_preset_choices <- function() {
  stats::setNames(names(edaca_gene_presets), vapply(edaca_gene_presets, `[[`, "", "label"))
}

## MSigDB collection that holds a gene set, from its name prefix.
collection_of_set <- function(set_name) {
  if (startsWith(set_name, "HALLMARK_")) "H"
  else if (startsWith(set_name, "REACTOME_")) "REACTOME"
  else if (startsWith(set_name, "GOBP_")) "GOBP"
  else "CGP"
}

## Gene symbols of one or more MSigDB gene sets (union). Stops with a clear
## message if a set is not found in the installed MSigDB version.
genes_from_sets <- function(set_names) {
  out <- character(0)
  for (nm in set_names) {
    gs <- load_gene_sets(collection_of_set(nm))
    g <- unique(gs$gene_symbol[gs$gs_name == nm])
    if (length(g) == 0) {
      stop(sprintf("Gene set %s was not found in the installed MSigDB version: search for it with 'Search MSigDB gene sets'.", nm))
    }
    out <- union(out, g)
  }
  out
}

## Genes of a predefined list, with a description for summaries and reports.
preset_genes <- function(key) {
  p <- edaca_gene_presets[[key]]
  if (is.null(p)) stop("Unknown predefined gene list.")
  genes <- if (!is.null(p$genes)) p$genes else genes_from_sets(p$sets)
  list(genes = genes,
       description = sprintf("%s (%s%s)", p$label,
                             if (!is.null(p$sets)) paste0(paste(p$sets, collapse = " + "), "; ") else "",
                             p$source))
}

## Gene sets whose name contains all the keywords (English, case-insensitive),
## e.g. "golgi glycosylation", "mesenchymal", "cell cycle".
search_gene_sets <- function(query, collection = "H", max_results = 200) {
  words <- toupper(unlist(strsplit(trimws(query), "[[:space:],_]+")))
  words <- words[nzchar(words)]
  if (!length(words)) return(character(0))
  gs <- load_gene_sets(collection)
  sizes <- table(gs$gs_name)
  nm <- names(sizes)
  hit <- Reduce(`&`, lapply(words, function(w) grepl(w, nm, fixed = TRUE)))
  nm <- nm[hit]
  nm <- nm[order(nchar(nm))]
  utils::head(stats::setNames(nm, sprintf("%s (%d genes)", nm, as.integer(sizes[nm]))), max_results)
}

## ---- UMAP -----------------------------------------------------------------------------
## UMAP of the training samples on the same scaled log-CPM used for the PCA;
## other samples are placed with the trained UMAP model. Good to see groups,
## but distances between groups are not interpretable as in a PCA.
compute_training_umap <- function(prep, pca, seed = 2128, n_neighbors = 15, min_dist = 0.3) {
  if (!requireNamespace("uwot", quietly = TRUE)) stop("UMAP needs the package uwot: install.packages(\"uwot\").")
  x <- t(edaca_vis_logcpm(dds_counts(prep$train)))[, pca$genes, drop = FALSE]
  x <- plain_matrix(scale(x, center = pca$center, scale = pca$scale))
  set.seed(seed)
  model <- uwot::umap(x, n_neighbors = min(n_neighbors, nrow(x) - 1), min_dist = min_dist,
                      n_threads = 1, ret_model = TRUE, verbose = FALSE)
  list(model = model, train_coords = model$embedding, pca = pca)
}

## Drop the attributes added by scale(): uwot would otherwise reuse them.
plain_matrix <- function(x) matrix(as.numeric(x), nrow(x), dimnames = dimnames(x))

project_umap <- function(umap, counts, seed = 2128) {
  x <- t(edaca_vis_logcpm(counts))[, umap$pca$genes, drop = FALSE]
  x <- plain_matrix(scale(x, center = umap$pca$center, scale = umap$pca$scale))
  set.seed(seed)
  uwot::umap_transform(x, umap$model, n_threads = 1, verbose = FALSE)
}

## Short explanation under an input, in plain language (used by ui.R and server.R).
hint <- function(...) htmltools::tags$small(class = "text-muted",
                                             style = "display:block;margin:-8px 0 12px 0;", ...)
