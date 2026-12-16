## EDACA server. Packages are loaded in global.R; the analysis is done by the
## functions in R/edaca_core.R, the same ones used by the benchmark scripts.

example_counts_path <- "data_mrna_seq_read_counts.txt.gz"
example_design_path <- "design_data_mrna_seq_read_counts.txt"

shinyServer(function(input, output, session) {

  ## ---- Helpers ---------------------------------------------------------------

  ## Raw (unvalidated) inputs for one tab: example files or uploads.
  load_raw <- function(use_example, counts_file, design_file) {
    if (isTRUE(use_example) && is.null(counts_file) && is.null(design_file)) {
      list(counts = read_counts_file(example_counts_path),
           design = read_design_file(example_design_path), name = "example")
    } else {
      validate(need(counts_file, "Upload an expression file or tick the example box."),
               need(design_file, "Upload a design file or tick the example box."))
      list(counts = read_counts_file(counts_file$datapath),
           design = read_design_file(design_file$datapath),
           name = tools::file_path_sans_ext(counts_file$name))
    }
  }

  ## Run an expression and turn errors into a visible validation message.
  safely <- function(expr) {
    tryCatch(expr, error = function(e) validate(need(FALSE, conditionMessage(e))))
  }

  num <- function(x) as.numeric(x)

  ## Split request for validate_inputs(): NULL = T/F row of the design file.
  split_request <- function(sfx = "") {
    if (!identical(input[[paste0("split_mode", sfx)]], "auto")) return(NULL)
    list(fraction = num(input[[paste0("train_frac", sfx)]]),
         seed = num(input[[paste0("split_seed", sfx)]]))
  }

  ## Download of the validated design (samples used, T/F actually applied).
  design_download <- function(checked, raw, sfx) {
    downloadHandler(
      filename = function() sprintf("design_%s%s.txt", raw()$name,
                                    if (identical(input[[paste0("split_mode", sfx)]], "auto"))
                                      sprintf("_split%.0f_seed%d", 100 * num(input[[paste0("train_frac", sfx)]]),
                                              as.integer(num(input[[paste0("split_seed", sfx)]]))) else ""),
      content = function(file) write_design_file(checked()$design, file)
    )
  }

  ## In observers a validation message would not be shown anywhere: show
  ## errors as a notification instead.
  notify <- function(expr) {
    tryCatch(expr, error = function(e) {
      showNotification(conditionMessage(e), type = "error", duration = 12)
      NULL
    })
  }

  ## Genes requested in a tab (sfx "" or "2"): mode for run_edaca(), the genes
  ## of a list and a description for summaries and reports.
  resolve_gene_request <- function(sfx) {
    inp <- function(x) input[[paste0(x, sfx)]]
    switch(inp("selector") %||% "variance",
      variance = list(mode = "variance", genes = NULL, source = NULL),
      preset = {
        p <- preset_genes(inp("preset"))
        list(mode = "list", genes = p$genes, source = p$description)
      },
      msigdb = {
        sets <- inp("msig_sets")
        if (!length(sets)) stop("Search and select at least one MSigDB gene set.")
        list(mode = "list", genes = genes_from_sets(sets),
             source = sprintf("MSigDB gene set(s) %s", paste(sets, collapse = " + ")))
      },
      pred_list = list(mode = "list", genes = parse_gene_text(inp("predictor_list")),
                       source = "a user-supplied gene list"))
  }

  ## Description of a predefined list and search box of MSigDB, for both tabs.
  for (sfx in c("", "2")) local({
    sfx <- sfx
    output[[paste0("preset_info", sfx)]] <- renderUI({
      p <- edaca_gene_presets[[input[[paste0("preset", sfx)]]]]
      req(p)
      n <- if (!is.null(p$genes)) length(p$genes) else
        tryCatch(length(genes_from_sets(p$sets)), error = function(e) NA)
      hint(sprintf("Source: %s%s. %s", p$source,
                   if (!is.null(p$sets)) sprintf(" (%s)", paste(p$sets, collapse = " + ")) else "",
                   if (is.na(n)) "The gene set will be loaded from MSigDB when the model is trained."
                   else sprintf("%d genes before matching them to your data.", n)))
    })
    output[[paste0("msig_sets_ui", sfx)]] <- renderUI({
      q <- input[[paste0("msig_query", sfx)]]
      if (is.null(q) || nchar(trimws(q)) < 3) return(hint("Type at least 3 letters to search."))
      hits <- tryCatch(search_gene_sets(q, input[[paste0("msig_collection", sfx)]]),
                       error = function(e) structure(character(0), msg = conditionMessage(e)))
      if (!is.null(attr(hits, "msg"))) return(div(class = "shiny-output-error-validation", attr(hits, "msg")))
      if (!length(hits)) return(hint("No gene set matches these keywords in this collection."))
      selectizeInput(paste0("msig_sets", sfx), sprintf("Matching gene sets (%d):", length(hits)),
                     choices = hits, multiple = TRUE)
    })
  })

  ## Positive class selector: shown only for two-class problems, the only case
  ## in which the choice changes any metric (see fit_edaca_model()).
  positive_selector <- function(id, v) {
    cls <- sort(unique(v$design$class))
    if (length(cls) == 2) {
      selectInput(id, "Positive class (two-class problems):", choices = cls, selected = cls[1])
    } else {
      helpText(sprintf("%d classes: no positive class is needed (per-class metrics are one-vs-rest).",
                       length(cls)))
    }
  }

  ## Selector of the classes to exclude, built from the design file.
  ## Classes listed in edaca_default_excluded_classes are pre-selected.
  exclude_selector <- function(id, raw) {
    cls <- sort(unique(stats::na.omit(raw$design$class)))
    selectizeInput(id, "Classes to exclude from the analysis:",
                   choices = cls,
                   selected = intersect(edaca_default_excluded_classes, cls),
                   multiple = TRUE)
  }

  ## ---- Tab 1: data ----------------------------------------------------------

  raw1 <- reactive(safely(load_raw(input$use_example, input$file3, input$file4)))

  output$exclude_ui <- renderUI(exclude_selector("exclude_classes", raw1()))
  output$positive_ui <- renderUI(positive_selector("positive_class", checked1()))

  checked1 <- reactive({
    r <- raw1()
    safely(validate_inputs(r$counts, r$design, cv_folds = num(input$cross_val),
                           exclude_classes = input$exclude_classes,
                           split = split_request("")))
  })

  output$data_report <- renderText(format_data_report(checked1()))

  output$results8 <- renderDT({
    datatable(raw1()$counts, options = list(scrollX = TRUE, pageLength = 10))
  })

  ## With the automatic split, show the T/F actually assigned.
  output$results9 <- renderDT({
    d <- if (identical(input$split_mode, "auto")) checked1()$design else raw1()$design
    cls <- if (!is.null(d$class_original)) d$class_original else d$class
    datatable(data.frame(sample = d$sample, class = cls, train = d$train),
              options = list(pageLength = 10))
  })

  output$download_design <- design_download(checked1, raw1, "")

  ## ---- Tab 1: training and test ---------------------------------------------

  results2 <- eventReactive(input$run, {
    v <- checked1()
    g <- safely(resolve_gene_request(""))
    withProgress(message = "Training and testing, please wait...", value = 0.2, {
      safely(run_edaca(
        v, method = input$method,
        gene_mode = g$mode, n_genes = num(input$vars_num), gene_list = g$genes,
        cv_folds = num(input$cross_val), cv_repeats = num(input$repeats_num),
        tune_length = num(input$tuneLength), seed = num(input$seed),
        positive = input$positive_class, gene_source = g$source))
    })
  })

  ## show the results as soon as a run ends
  observeEvent(results2(), updateTabsetPanel(session, "results_tabs", selected = "2 · Results"))

  ## ---- Tab 1: plain-language results ----------------------------------------

  output$plain_summary <- renderUI({
    r <- results2()
    HTML(paste0("<p>", htmltools::htmlEscape(plain_summary(r)), "</p>", collapse = ""))
  })

  output$glossary <- renderUI({
    tags$ul(lapply(edaca_glossary, tags$li))
  })

  output$download_report <- downloadHandler(
    filename = function() {
      p <- results2()$params
      sprintf("EDACA_report_%s_%s_seed%d.html", raw1()$name, p$method, p$seed)
    },
    content = function(file) {
      html <- build_html_report(results2(), data_report = format_data_report(checked1()),
                                importance = importance_rv(), enrichment = enrichment_rv())
      writeLines(html, file, useBytes = TRUE)
    }
  )

  ## ---- Tab 1: genes -------------------------------------------------------------

  importance_rv <- reactiveVal(NULL)
  enrichment_rv <- reactiveVal(NULL)
  observeEvent(results2(), { importance_rv(NULL); enrichment_rv(NULL) })

  observeEvent(input$run_importance, {
    r <- results2()
    withProgress(message = "Computing gene importance...", value = 0.3, {
      imp <- notify(gene_importance(r, input$imp_method))
      if (!is.null(imp)) importance_rv(imp)
    })
  })

  importance_or_variance <- reactive({
    imp <- importance_rv()
    if (!is.null(imp)) return(imp)
    r <- results2()
    ## before importance is computed: genes in variance order (as selected)
    ann <- annotate_genes(r$prep$genes)
    data.frame(gene_id = ann$gene_id, label = ann$label, stringsAsFactors = FALSE)
  })

  output$importance_note <- renderText({
    imp <- importance_rv()
    validate(need(imp, "Train a model, then click 'Compute gene importance'."))
    sprintf("%d genes ranked by %s. Importance is scaled from 0 (least) to 100 (most important); 'highest_in' is the class with the highest mean expression.",
            nrow(imp), attr(imp, "method"))
  })

  output$importance_plot <- renderPlotly({
    imp <- importance_rv(); req(imp)
    top <- utils::head(imp, 25)
    top$label <- factor(top$label, levels = rev(unique(top$label)))
    plot_ly(top, x = ~importance, y = ~label, color = ~highest_in, type = "bar", orientation = "h",
            text = ~paste0(gene_id, "<br>highest in ", highest_in), hoverinfo = "text+x") %>%
      layout(title = "Top 25 genes", xaxis = list(title = "Importance (0-100)"),
             yaxis = list(title = ""), legend = list(title = list(text = "Highest in")))
  })

  output$importance_table <- renderDT({
    imp <- importance_rv(); req(imp)
    show <- imp
    show$gene <- ifelse(is.na(show$link), htmltools::htmlEscape(show$label),
                        sprintf('<a href="%s" target="_blank">%s</a>', show$link, htmltools::htmlEscape(show$label)))
    show <- show[, c("rank", "gene", "gene_id", "importance", "highest_in",
                     grep("^mean_logCPM_", names(show), value = TRUE))]
    datatable(show, escape = FALSE, rownames = FALSE, options = list(pageLength = 15, scrollX = TRUE))
  })

  output$download_importance <- downloadHandler(
    filename = function() sprintf("EDACA_gene_importance_%s_%s.txt", raw1()$name, results2()$params$method),
    content = function(file) utils::write.table(importance_rv(), file, sep = "\t", quote = FALSE, row.names = FALSE)
  )

  output$gene_choice_ui <- renderUI({
    g <- importance_or_variance()
    selectizeInput("gene_choice", "Gene:", choices = stats::setNames(g$gene_id, g$label),
                   selected = g$gene_id[1])
  })

  output$gene_boxplot <- renderPlotly({
    r <- results2(); req(input$gene_choice, input$gene_choice %in% r$prep$genes)
    d <- gene_expression_by_class(r, input$gene_choice)
    lab <- annotate_genes(input$gene_choice)$label
    plot_ly(d, x = ~class, y = ~logCPM, color = ~set, type = "box", boxpoints = "all",
            jitter = 0.4, pointpos = 0, text = ~sample, hoverinfo = "text+y") %>%
      layout(boxmode = "group", title = sprintf("%s: expression by class", lab),
             xaxis = list(title = ""), yaxis = list(title = "log2 CPM"))
  })

  observeEvent(input$run_enrichment, {
    r <- results2()
    imp <- importance_rv()
    if (is.null(imp)) {
      showNotification("Compute gene importance first.", type = "warning")
      return()
    }
    withProgress(message = "Running pathway enrichment...", value = 0.3, {
      gs <- notify(load_gene_sets(input$enr_collection))
      if (is.null(gs)) return()
      top <- utils::head(imp$gene_id, input$enr_top)
      enr <- notify(enrichment_test(top, r$prep$kept, gs))
      if (is.null(enr)) return()
      attr(enr, "description") <- sprintf(
        "Top %d genes (%s) tested against the %d genes expressed in the training samples; collection: %s.",
        length(top), attr(imp, "method"), length(r$prep$kept),
        names(edaca_collections)[match(input$enr_collection, edaca_collections)])
      enrichment_rv(enr)
    })
  })

  output$enrichment_note <- renderText({
    enr <- enrichment_rv()
    validate(need(!is.null(enr), "Compute gene importance, then click 'Run enrichment'."))
    paste(c(attr(enr, "description"),
            if (nrow(enr) == 0) "No gene set contains at least 2 of the top genes."
            else sprintf("Gene sets with FDR < 0.05: %d of %d tested.", sum(enr$FDR < 0.05), nrow(enr)),
            "Note: the model genes were chosen among the most variable genes, so some enrichment can reflect that choice as well as the classes."),
          collapse = "\n")
  })

  output$enrichment_table <- renderDT({
    enr <- enrichment_rv(); req(enr, nrow(enr) > 0)
    datatable(enr, rownames = FALSE, options = list(pageLength = 10, scrollX = TRUE))
  })

  ## ---- Tab 1: samples -----------------------------------------------------------

  umap_result <- reactive({
    r <- results2()
    withProgress(message = "Computing UMAP...", value = 0.4,
                 safely(compute_training_umap(r$prep, r$pca, seed = r$params$seed)))
  })

  output$pca_plot <- renderPlotly({
    r <- results2()
    validate(need(r$pca, "The sample map could not be computed for this run."))
    pca <- r$pca
    pred <- r$test$predictions
    if (identical(input$map_type, "umap")) {
      u <- umap_result()
      tr_xy <- u$train_coords
      te_xy <- safely(project_umap(u, dds_counts(r$prep$test), seed = r$params$seed))
      axis_x <- "UMAP 1"; axis_y <- "UMAP 2"
    } else {
      tr_xy <- pca$train_scores[, 1:2]
      te_xy <- project_pca(pca, dds_counts(r$prep$test))$scores[, 1:2]
      ve <- pca$var_explained
      axis_x <- sprintf("PC1 (%.1f%% of variance)", 100 * ve[1])
      axis_y <- sprintf("PC2 (%.1f%% of variance)", 100 * ve[2])
    }
    te <- list(scores = te_xy)
    d <- rbind(
      data.frame(PC1 = tr_xy[, 1], PC2 = tr_xy[, 2], sample = rownames(pca$train_scores),
                 class = pca$train_class, set = "training", wrong = FALSE, predicted = NA_character_),
      data.frame(PC1 = te$scores[, 1], PC2 = te$scores[, 2], sample = pred$sample,
                 class = pred$true_class, set = "test",
                 wrong = pred$true_class != pred$predicted_class, predicted = pred$predicted_class))
    d$hover <- ifelse(d$set == "test",
                      sprintf("%s (test)<br>true: %s<br>predicted: %s", d$sample, d$class, d$predicted),
                      sprintf("%s (training)<br>class: %s", d$sample, d$class))
    plot_ly(d, x = ~PC1, y = ~PC2, color = ~class, symbol = ~set, symbols = c("diamond", "circle"),
            text = ~hover, hoverinfo = "text", type = "scatter", mode = "markers",
            marker = list(size = 8, opacity = 0.8)) %>%
      add_markers(data = d[d$wrong, ], x = ~PC1, y = ~PC2, inherit = FALSE, name = "misclassified (test)",
                  marker = list(size = 15, color = "rgba(0,0,0,0)", line = list(color = "black", width = 2)),
                  hoverinfo = "skip") %>%
      layout(xaxis = list(title = axis_x), yaxis = list(title = axis_y))
  })

  output$heatmap_plot <- renderPlotly({
    r <- results2()
    g <- importance_or_variance()
    genes <- utils::head(g$gene_id, input$heat_n)
    h <- heatmap_matrix(r, genes)
    labels <- make.unique(g$label[match(rownames(h$z), g$gene_id)])
    ## class boundaries as vertical lines with labels on top
    runs <- rle(h$info$class)
    ends <- cumsum(runs$lengths); starts <- c(1, utils::head(ends, -1) + 1)
    shapes <- lapply(utils::head(ends, -1), function(e) list(type = "line", x0 = e + 0.5, x1 = e + 0.5,
                                                             y0 = -0.5, y1 = nrow(h$z) - 0.5,
                                                             line = list(color = "black", width = 2)))
    ann <- lapply(seq_along(runs$values), function(i) list(x = (starts[i] + ends[i]) / 2, y = nrow(h$z) - 0.5,
                                                           text = runs$values[i], showarrow = FALSE,
                                                           yanchor = "bottom", font = list(size = 13)))
    for (i in seq_along(ann)) ann[[i]]$y <- -0.5         # top edge (y axis reversed)
    hover <- outer(labels, seq_len(ncol(h$z)), function(gl, j)
      sprintf("%s<br>%s (%s, %s)", gl, h$info$sample[j], h$info$class[j], h$info$set[j]))
    plot_ly(x = seq_len(ncol(h$z)), y = labels, z = h$z, type = "heatmap",
            colors = colorRamp(c("#2166AC", "#F7F7F7", "#B2182B")), zmin = -3, zmax = 3,
            text = hover, hoverinfo = "text+z", colorbar = list(title = "z-score")) %>%
      layout(shapes = shapes, annotations = ann,
             xaxis = list(title = "Samples (ordered by class)", showticklabels = FALSE),
             yaxis = list(title = "", autorange = "reversed"),
             margin = list(t = 60))
  })

  output$summaryTrain <- renderPrint({
    MLSeq::trained(results2()$fit)
  })

  output$show_training_results <- renderDT({
    tab <- training_table(results2()$fit)
    num_cols <- vapply(tab, is.numeric, logical(1))
    tab[num_cols] <- lapply(tab[num_cols], round, 4)
    datatable(tab, options = list(scrollX = TRUE))
  })

  output$costPlot <- renderPlotly({
    tr <- MLSeq::trained(results2()$fit)
    validate(need(inherits(tr, "train"),
                  "This plot is available for the caret-based algorithms; count-based algorithms are tuned internally by MLSeq."))
    res <- tr$results
    pars <- names(tr$bestTune)
    ## Each point is one hyperparameter setting, not a training iteration.
    ## With a single numeric hyperparameter (e.g. mtry, cost, k) it is used as
    ## the x axis (log scale when its values span more than a factor of 20);
    ## otherwise points are numbered and the setting is shown on hover.
    one_num <- length(pars) == 1 && is.numeric(res[[pars]])
    if (one_num) {
      res <- res[order(res[[pars]]), ]
      res$x <- res[[pars]]
      x_title <- sprintf("Hyperparameter value: %s", pars)
      x_type <- if (all(res$x > 0) && max(res$x) / min(res$x) > 20) "log" else "linear"
    } else {
      res$x <- seq_len(nrow(res))
      x_title <- sprintf("Hyperparameter setting (%s)", paste(pars, collapse = ", "))
      x_type <- "linear"
    }
    res$setting <- apply(res[pars], 1, function(r) paste(pars, "=", trimws(r), collapse = ", "))
    best <- merge(tr$bestTune, res)
    plot_ly(res, x = ~x, text = ~setting, hoverinfo = "text+y") %>%
      add_trace(y = ~Kappa, name = "Kappa (mean ± SD over folds)", type = "scatter",
                mode = "lines+markers", error_y = list(array = ~KappaSD)) %>%
      add_trace(y = ~Accuracy, name = "Accuracy (mean ± SD over folds)", type = "scatter",
                mode = "lines+markers", error_y = list(array = ~AccuracySD)) %>%
      add_markers(data = best, x = ~x, y = ~Kappa, name = "Selected setting",
                  marker = list(size = 14, symbol = "star", color = "black"),
                  error_y = NULL) %>%
      layout(title = "Cross-validated performance for each hyperparameter setting",
             xaxis = list(title = x_title, type = x_type),
             yaxis = list(title = "Cross-validated value"))
  })

  output$summary <- renderText({
    r <- results2()
    p <- r$params
    pred <- r$test$predictions
    n_right <- sum(pred$true_class == pred$predicted_class)
    predictor_info <- if (p$gene_mode == "variance") {
      sprintf("Number of predictors with the highest variance (training samples): %d", p$n_genes)
    } else {
      sprintf("Predictors used (%d, from %s): %s", p$n_genes, p$gene_source %||% "a gene list",
              paste(r$prep$genes, collapse = ", "))
    }
    paste(c(
      sprintf("You picked the algorithm: %s", p$method),
      describe_positive(p$positive, p$levels),
      predictor_info,
      sprintf("Cross Validation Fold: %d", p$cv_folds),
      sprintf("Number of Repeats: %d", p$cv_repeats),
      sprintf("Tuning grid size (values tried for each hyperparameter): %d", p$tune_length),
      sprintf("Random seed: %d", p$seed),
      sprintf("Cross-validated kappa (training set): %.4f%s", r$cv$cv_kappa,
              if (identical(r$cv$cv_source, "EDACA folds"))
                sprintf(" (out-of-fold predictions on EDACA's folds; MLSeq's internal estimate: %.4f)", r$cv$cv_kappa_mlseq) else ""),
      sprintf("Total Comparisons: %d", nrow(pred)),
      if (isTRUE(r$test$n_missing > 0))
        sprintf("Samples with no usable prediction (counted as wrong): %d", r$test$n_missing),
      sprintf("Right predictions: %d", n_right),
      sprintf("Wrong predictions: %d", nrow(pred) - n_right),
      sprintf("Testing Accuracy: %.4f", n_right / nrow(pred)),
      sprintf("Testing Kappa: %.4f", r$test$overall["Kappa"]),
      sprintf("Testing Balanced Accuracy (mean over classes): %.4f", r$test$balanced_accuracy),
      sprintf("Training time: %.1f s", r$time_s),
      if (length(r$prep$notes)) c("", r$prep$notes)
    ), collapse = "\n")
  })

  output$download_model <- downloadHandler(
    filename = function() {
      p <- results2()$params
      sprintf("EDACA_model_%s_%s_%dgenes_seed%d.rds", raw1()$name, p$method, p$n_genes, p$seed)
    },
    content = function(file) {
      r <- results2()
      save_edaca_model(package_edaca_model(r$fit, r$prep, r$params, r$cv, r$test,
                                           data_name = raw1()$name,
                                           excluded_classes = input$exclude_classes,
                                           pca = r$pca, importance = importance_rv()), file)
    }
  )

  output$show_result_classification <- renderDT({
    datatable(results2()$test$predictions, options = list(pageLength = 10))
  })

  output$show_result_summary <- renderDT({
    r <- results2()
    p <- r$params
    pred <- r$test$predictions
    n_right <- sum(pred$true_class == pred$predicted_class)
    datatable(data.frame(
      "Total Comparisons" = nrow(pred), "Correct Predictions" = n_right,
      "Testing Accuracy" = round(n_right / nrow(pred), 4),
      "Method" = p$method, "Number of Folds" = p$cv_folds,
      "Number of Repeats" = p$cv_repeats, "Tune Length" = p$tune_length,
      "Number of Predictors" = p$n_genes, "Seed" = p$seed,
      check.names = FALSE), options = list(dom = "t"))
  })

  output$cmPlot <- renderPlotly({
    cm <- results2()$test$confusion             # rows = Prediction, cols = Reference
    m <- t(unclass(cm))                         # rows = True, cols = Predicted
    total <- sum(m)
    ann <- list()
    for (i in seq_len(nrow(m))) for (j in seq_len(ncol(m))) {
      ann[[length(ann) + 1]] <- list(
        x = colnames(m)[j], y = rownames(m)[i],
        text = sprintf("%d (%.1f%%)", m[i, j], 100 * m[i, j] / total),
        showarrow = FALSE,
        font = list(color = if (m[i, j] > max(m) / 2) "white" else "#2b3640", size = 12))
    }
    plot_ly(x = colnames(m), y = rownames(m), z = m, type = "heatmap",
            colors = colorRamp(c("#e6eff1", "#2f6f7e")), hoverinfo = "x+y+z") %>%
      layout(title = "Confusion Matrix Heatmap",
             xaxis = list(title = "Predicted"), yaxis = list(title = "True"),
             annotations = ann)
  })

  overall_results <- reactive({
    o <- results2()$test$overall
    data.frame(values = round(o, 4), row.names = names(o))
  })

  by_class_results <- reactive(round(results2()$test$by_class, 4))

  output$show_overall_results <- renderDT(datatable(overall_results(), options = list(dom = "t")))

  output$show_overall_results_plot <- renderPlotly({
    o <- overall_results()
    plot_ly(x = rownames(o), y = o$values, type = "bar",
            marker = list(color = "#2f6f7e")) %>%
      layout(title = "Global results on the test set", xaxis = list(title = ""), yaxis = list(title = ""))
  })

  output$show_by_class_results <- renderDT(datatable(by_class_results(), options = list(scrollX = TRUE)))

  result_file_name <- function(prefix) {
    p <- results2()$params
    sprintf("%s_%s_method_%s_predictors_%d_fold_%d_repeats_%d_tuneLength_%d_seed_%d.txt",
            prefix, raw1()$name, p$method, p$n_genes, p$cv_folds, p$cv_repeats,
            p$tune_length, p$seed)
  }

  output$download_overall_results <- downloadHandler(
    filename = function() result_file_name("global_results"),
    content = function(file) utils::write.table(overall_results(), file, quote = FALSE, sep = "\t")
  )

  output$download_by_class_results <- downloadHandler(
    filename = function() result_file_name("class_results"),
    content = function(file) utils::write.table(by_class_results(), file, quote = FALSE, sep = "\t")
  )

  ## ---- Tab 2: comparison of all methods ---------------------------------------

  raw2 <- reactive(safely(load_raw(input$use_example2, input$file1, input$file2)))

  output$exclude_ui2 <- renderUI(exclude_selector("exclude_classes2", raw2()))
  output$positive_ui2 <- renderUI(positive_selector("positive_class2", checked2()))

  checked2 <- reactive({
    r <- raw2()
    safely(validate_inputs(r$counts, r$design, cv_folds = num(input$cross_val2),
                           exclude_classes = input$exclude_classes2,
                           split = split_request("2")))
  })

  output$data_report2 <- renderText(format_data_report(checked2()))

  output$download_design2 <- design_download(checked2, raw2, "2")

  comparison <- eventReactive(input$run2, {
    v <- checked2()
    validate(need(length(input$methods2) > 0, "Select at least one algorithm."))
    g <- safely(resolve_gene_request("2"))
    withProgress(message = "Comparing algorithms, please wait...", value = 0, {
      safely(compare_methods(
        v, methods = input$methods2, gene_mode = g$mode, n_genes = num(input$vars_num2),
        gene_list = g$genes, gene_source = g$source,
        cv_folds = num(input$cross_val2), cv_repeats = 1, tune_length = num(input$tuneLength2),
        seed = num(input$seed2), positive = input$positive_class2,
        progress = function(i, n, m) {
          incProgress(1 / n, detail = sprintf("%s done (%d of %d)", m, i, n))
        }))
    })
  })

  output$explore_methods <- renderDT({
    r <- comparison()$ranking
    tab <- data.frame(
      "rank" = seq_len(nrow(r)), "method" = r$method,
      "CV kappa (pooled)" = round(r$cv_kappa, 4),
      "CV computed by" = r$cv_source,
      "MLSeq internal CV kappa" = ifelse(r$cv_source == "EDACA folds", round(r$cv_kappa_mlseq, 4), NA),
      "CV kappa (mean over folds)" = round(r$cv_kappa_mean, 4),
      "CV kappa SD" = round(r$cv_kappa_sd, 4),
      "CV accuracy" = round(r$cv_accuracy, 4),
      "time (s)" = r$time_s, "error" = r$error, check.names = FALSE)
    datatable(tab, rownames = FALSE, options = list(pageLength = 30, scrollX = TRUE))
  })

  output$choose_method_ui <- renderUI({
    r <- comparison()$ranking
    ok <- r$method[!is.na(r$cv_kappa)]
    tagList(
      selectInput("chosen_method", "Algorithm to evaluate on the test set:",
                  choices = ok, selected = ok[1]),
      actionButton("run_test", "Evaluate on the test set"))
  })

  chosen <- eventReactive(input$run_test, {
    safely(evaluate_chosen(comparison(), input$chosen_method))
  })

  output$chosen_summary <- renderText({
    t <- chosen()
    p <- t$params
    genes_txt <- if (p$gene_mode == "variance") {
      "genes with the highest variance in the training samples"
    } else sprintf("genes from %s", p$gene_source %||% "a gene list")
    note <- edaca_tuning_note(t$method, p$n_genes, ncol(t$prep$train), length(p$levels), p$tune_length)
    paste(c(
      sprintf("Algorithm: %s (chosen after ranking by cross-validated kappa)", t$method),
      sprintf("Predictors: %d %s", p$n_genes, genes_txt),
      sprintf("Cross-validation: %d folds, %d repeat(s); tuning grid size %d; seed %d",
              p$cv_folds, p$cv_repeats, p$tune_length, p$seed),
      if (!is.null(note)) sprintf("Settings for %s: %s", t$method, note),
      describe_positive(p$positive, p$levels),
      sprintf("Test samples: %d", nrow(t$predictions)),
      if (isTRUE(t$n_missing > 0))
        sprintf("Samples with no usable prediction (counted as wrong): %d", t$n_missing),
      sprintf("Testing Accuracy: %.4f (95%% CI %.4f-%.4f), no-information rate %.4f",
              t$overall["Accuracy"], t$overall["AccuracyLower"],
              t$overall["AccuracyUpper"], t$overall["AccuracyNull"]),
      sprintf("Testing Kappa: %.4f", t$overall["Kappa"]),
      sprintf("Testing Balanced Accuracy (mean over classes): %.4f", t$balanced_accuracy),
      sprintf("Testing macro F1: %.4f", t$macro_f1)
    ), collapse = "\n")
  })

  output$chosen_confusion <- renderDT({
    m <- unclass(chosen()$confusion)
    datatable(as.data.frame.matrix(m), options = list(dom = "t"),
              caption = "Rows: predicted class; columns: true class")
  })

  output$download_model2_ui <- renderUI({
    chosen()
    downloadButton("download_model2", "Download this model (.rds)")
  })

  output$download_model2 <- downloadHandler(
    filename = function() {
      sprintf("EDACA_model_%s_%s_%dgenes_seed%d.rds", raw2()$name, chosen()$method,
              chosen()$params$n_genes, chosen()$params$seed)
    },
    content = function(file) {
      t <- chosen()
      save_edaca_model(package_edaca_model(t$fit, t$prep, t$params, t$cv, t,
                                           data_name = raw2()$name,
                                           excluded_classes = input$exclude_classes2), file)
    }
  )

  output$chosen_by_class <- renderDT(datatable(round(chosen()$by_class, 4), options = list(scrollX = TRUE)))

  ## ---- Tab 3: predict new samples with a saved model ---------------------------

  loaded_model <- reactive({
    if (identical(input$model_source, "pretrained")) {
      validate(need(length(input$pretrained_model) && nzchar(input$pretrained_model),
                    "No ready-made model is available in the folder 'models'."))
      safely(load_edaca_model(input$pretrained_model))
    } else {
      validate(need(input$model_file, "Upload a model saved by EDACA (.rds)."))
      safely(load_edaca_model(input$model_file$datapath))
    }
  })

  output$predict_pca <- renderPlotly({
    pr <- predictions(); m <- loaded_model()
    validate(need(!is.null(m$pca) && !is.null(pr$projection),
                  "This model does not contain the map of its training samples (saved with an older version of EDACA)."))
    tr <- m$pca$train_scores
    new <- pr$projection$scores
    d <- data.frame(PC1 = new[, 1], PC2 = new[, 2], sample = rownames(new),
                    class = pr$predictions$predicted_class,
                    outside = pr$predictions$outside_training_range)
    ve <- m$pca$var_explained
    plot_ly() %>%
      add_markers(x = tr[, 1], y = tr[, 2], name = "training samples",
                  text = paste("training:", m$pca$train_class), hoverinfo = "text",
                  marker = list(color = "rgba(150,150,150,0.35)", size = 6)) %>%
      add_markers(data = d, x = ~PC1, y = ~PC2, color = ~class,
                  symbol = ~ifelse(outside, "outside training range", "inside training range"),
                  symbols = c("circle", "x"),
                  text = ~paste0(sample, "<br>predicted: ", class), hoverinfo = "text",
                  marker = list(size = 10)) %>%
      layout(xaxis = list(title = sprintf("PC1 (%.1f%%)", 100 * ve[1])),
             yaxis = list(title = sprintf("PC2 (%.1f%%)", 100 * ve[2])))
  })

  output$model_card <- renderText(format_model_card(loaded_model()))

  predictions <- eventReactive(input$run_predict, {
    m <- loaded_model()
    validate(need(input$new_counts, "Upload an expression file for the new samples."))
    withProgress(message = "Predicting, please wait...", value = 0.3, {
      counts <- safely(read_counts_file(input$new_counts$datapath))
      labels <- if (!is.null(input$new_labels)) safely(read_labels_file(input$new_labels$datapath)) else NULL
      safely(predict_edaca_model(m, counts, labels))
    })
  })

  output$predict_notes <- renderText({
    pr <- predictions()
    tab <- table(factor(pr$predictions$predicted_class, levels = loaded_model()$levels))
    paste(c(sprintf("Samples classified: %d", nrow(pr$predictions)),
            sprintf("  %s: %d", names(tab), as.integer(tab)),
            if ("outside_training_range" %in% names(pr$predictions))
              sprintf("Samples outside the range of the training data: %d", sum(pr$predictions$outside_training_range)),
            if (length(pr$notes)) c("", pr$notes)), collapse = "\n")
  })

  output$predictions <- renderDT({
    datatable(predictions()$predictions, options = list(pageLength = 15, scrollX = TRUE))
  })

  output$download_predictions <- downloadHandler(
    filename = function() sprintf("EDACA_predictions_%s.txt",
                                  tools::file_path_sans_ext(input$new_counts$name)),
    content = function(file) utils::write.table(predictions()$predictions, file,
                                                sep = "\t", quote = FALSE, row.names = FALSE)
  )

  output$predict_performance <- renderText({
    perf <- predictions()$performance
    validate(need(perf, "Upload the known classes of the new samples to see the agreement."))
    o <- perf$overall
    paste(c(sprintf("Samples with a known class: %d", perf$n),
            sprintf("Accuracy: %.4f (95%% CI %.4f-%.4f), no-information rate %.4f",
                    o["Accuracy"], o["AccuracyLower"], o["AccuracyUpper"], o["AccuracyNull"]),
            sprintf("Kappa: %.4f", o["Kappa"]),
            sprintf("Balanced Accuracy (mean over classes): %.4f", perf$balanced_accuracy)),
          collapse = "\n")
  })

  output$predict_confusion <- renderDT({
    perf <- predictions()$performance
    req(perf)
    datatable(as.data.frame.matrix(unclass(perf$confusion)), options = list(dom = "t"),
              caption = "Rows: predicted class; columns: known class")
  })
})
