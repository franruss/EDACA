## EDACA user interface. Packages are loaded in global.R.

expression_help <- tagList(
  helpText("Expression file: raw read counts in tab-separated format, genes in rows and samples in columns (first lines shown below). Plain text, .gz and .zip files are accepted."),
  tags$pre("Gene    ID27  ID33  ID68  ID70\nA1BG     410     3    14     4\nA1CF     192   202   156    63\nGGACT     28    23    17    15\n...")
)

design_help <- tagList(
  helpText("Design file: three tab-separated rows with the sample identifiers, the known class of each sample, and 'T' (training) or 'F' (test). With the automatic stratified split the third row is not needed."),
  tags$pre("samples  ID27  ID33  ID68  ID70\ntype     CMS1  CMS2  CMS3  NotClassified\ntrain    T     T     T     F")
)


## How training and test samples are assigned (suffix "" for tab 1, "2" for tab 2).
split_inputs <- function(sfx = "") {
  id <- function(x) paste0(x, sfx)
  tagList(
    radioButtons(id("split_mode"), "Training and test samples:",
                 c("As in the T/F row of my design file" = "design",
                   "Automatic stratified split" = "auto")),
    conditionalPanel(sprintf("input.%s == 'auto'", id("split_mode")),
      sliderInput(id("train_frac"), "Share of samples used for training:",
                  min = 0.5, max = 0.9, value = 0.7, step = 0.05, width = 250),
      numericInput(id("split_seed"), "Random seed of the split:", value = 123, width = 200),
      helpText("The samples of each class are divided in the same proportion, so training and test sets have the same class balance. The split is drawn after the excluded classes are removed. Download the design file with the split to reuse it or to report it."))
  )
}

## Inputs to choose the genes used by the model (suffix "" for tab 1, "2" for tab 2).
gene_source_inputs <- function(sfx = "", default_n = 300) {
  id <- function(x) paste0(x, sfx)
  cond <- function(v) sprintf("input.%s == '%s'", id("selector"), v)
  tagList(
    radioButtons(id("selector"), "How to choose the genes:",
                 c("Genes with the highest variance in the training samples" = "variance",
                   "A predefined biological gene list" = "preset",
                   "Gene sets from MSigDB (Hallmark, Reactome, GO, signatures)" = "msigdb",
                   "My own list of genes" = "pred_list")),
    conditionalPanel(cond("preset"),
      selectInput(id("preset"), "Gene list:", edaca_preset_choices()),
      uiOutput(id("preset_info"))),
    conditionalPanel(cond("msigdb"),
      selectInput(id("msig_collection"), "Collection:", edaca_collections),
      textInput(id("msig_query"), "Search gene sets by keywords (in English):", placeholder = "e.g. golgi glycosylation, mesenchymal, cell cycle"),
      uiOutput(id("msig_sets_ui")),
      hint("Pick one or more gene sets: their genes are combined. Collections other than Hallmark need the R package msigdbdf.")),
    conditionalPanel(cond("pred_list"),
      textInput(id("predictor_list"), "Genes (symbols or Ensembl IDs, separated by commas):",
                paste(pam50_genes, collapse = ",")),
      hint("Genes that are missing or barely expressed are reported and left out.")),
    sliderInput(id("vars_num"), "Number of genes (maximum, for lists):", min = 2, max = edaca_max_genes,
                value = default_n, width = 600),
    hint("With a list longer than this number, the most variable genes of the list in the training samples are kept. A few hundred genes is usually a good start. Genes are always chosen on the training samples only.")
  )
}

## Pre-trained models shipped with the app (folder models/).
pretrained_models <- function() {
  f <- list.files("models", pattern = "\\.rds$", full.names = TRUE)
  stats::setNames(f, tools::file_path_sans_ext(basename(f)))
}

  shinyUI(fluidPage(
    theme = shinytheme("yeti"),
    tags$head(
      tags$link(rel = "stylesheet",
                href = "https://fonts.googleapis.com/css2?family=Ubuntu:wght@400;500;700&display=swap"),
      tags$style(HTML("
      :root {
        --blu-scuro: #1f3a4d;
        --petrolio: #2f6f7e;
        --petrolio-scuro: #245661;
        --testo: #2b3640;
        --bordo: #d5dde2;
        --sfondo: #f5f8f9;
        --errore: #a63d2f;
        --avviso: #b86e1d;
      }

      body, h1, h2, h3, h4, h5, h6, .btn, .navbar {
        font-family: Ubuntu, 'Helvetica Neue', Arial, sans-serif;
      }
      body {color: var(--testo);}
      h3, h4 {font-weight: 500; color: var(--blu-scuro);}
      a {color: var(--petrolio);}
      a:hover {color: var(--petrolio-scuro);}

      /* Barra di navigazione */
      .navbar {font-size: 16px;}
      .navbar-default {background-color: var(--blu-scuro); border-color: var(--blu-scuro);}
      .navbar-default .navbar-brand,
      .navbar-default .navbar-brand:hover {color: #ffffff; font-weight: bold;}
      .navbar-default .navbar-nav > li > a {color: #d3dfe5;}
      .navbar-default .navbar-nav > li > a:hover {color: #ffffff; background-color: #2a4b61;}
      .navbar-default .navbar-nav > .active > a,
      .navbar-default .navbar-nav > .active > a:hover,
      .navbar-default .navbar-nav > .active > a:focus {
        color: #ffffff; background-color: var(--petrolio);
      }

      /* Pulsanti */
      .btn {
        color: #ffffff; background-color: var(--petrolio);
        border-color: var(--petrolio); border-radius: 4px;
      }
      .btn:hover, .btn:focus, .btn:active, .btn:active:hover, .btn:active:focus {
        color: #ffffff; background-color: var(--petrolio-scuro);
        border-color: var(--petrolio-scuro);
      }

      /* Messaggi */
      .shiny-output-error-validation {color: var(--errore); font-weight: 500;}
      #shiny-notification-panel {top: 70px; bottom: auto; right: 20px; width: 340px;}
      .shiny-notification {
        color: var(--testo); background-color: #ffffff; opacity: 1;
        border: 1px solid var(--bordo); border-left: 4px solid var(--petrolio);
        border-radius: 4px; box-shadow: 0 2px 8px rgba(0,0,0,0.12);
      }
      .shiny-notification-warning {border-left-color: var(--avviso);}
      .shiny-notification-error {border-left-color: var(--errore);}
      .progress-bar {background-color: var(--petrolio);}

      /* Riquadri EDACA */
      .edaca-summary p {font-size: 15px; line-height: 1.6;}
      .edaca-box {
        background: var(--sfondo); border-left: 4px solid var(--petrolio);
        border-radius: 0 4px 4px 0; padding: 12px 16px; margin: 12px 0;
      }"
  ))),

  titlePanel("EDACA: Expression DAta Classifier App"),
  navbarPage("A Web App for Classifying RNASeq Expression Data (version 0.2.1, 14/December/2026)",

    ## ---- Tab 1: one method, trained and tested -------------------------------
    tabPanel("Supervised Machine Learning Algorithms",
      sidebarLayout(
        sidebarPanel(
          h4("1. Data"),
          expression_help, design_help,
          checkboxInput("use_example", "Use the example dataset (TCGA colon adenocarcinoma, CMS classes)", value = TRUE),
          fileInput("file3", "Upload an expression file",
                    accept = c("text/plain", "text/tab-separated-values", ".txt", ".tsv", ".gz", ".zip")),
          fileInput("file4", "Upload a design file",
                    accept = c("text/plain", "text/tab-separated-values", ".txt", ".tsv")),
          split_inputs(""),
          uiOutput("exclude_ui"),
          hint("Samples of the excluded classes are removed before the analysis (for example 'NotClassified', which is not a biological subtype)."),
          uiOutput("positive_ui"),

          h4("2. Genes used by the model"),
          gene_source_inputs(""),

          h4("3. Algorithm and validation"),
          selectInput("method", "Classification algorithm:", edaca_method_choices()),
          hint("Not sure which one? Use the tab 'Look for the Best Machine Learning Tools' to compare them all on your data."),
          sliderInput("cross_val", "Cross-validation folds:", min = 2, max = 10, value = 4, width = 200),
          hint("The training samples are split into this many parts to choose the model settings without touching the test samples."),
          sliderInput("repeats_num", "Number of repeats:", min = 1, max = 4, value = 1, width = 200),
          hint("Repeating the cross-validation with different splits gives more stable choices but takes longer."),
          sliderInput("tuneLength", "Tuning grid size (values tried for each hyperparameter):", min = 1, max = 10, value = 3, width = 200),
          hint("How many values of each internal setting of the algorithm are tried. Larger = more thorough but slower."),
          numericInput("seed", "Random seed:", value = 2128, width = 200),
          hint("Keep the same seed to obtain exactly the same results again."),
          actionButton("run", "Train and Test!"),
          width = 10
        ),
        mainPanel(
          tabsetPanel(id = "results_tabs",
            tabPanel("1 · Data",
              h4("Data check"), verbatimTextOutput("data_report"),
              h4("Your expression file"), DTOutput("results8"),
              h4("Your design file"),
              downloadButton("download_design", "Download the design file with this split"),
              DTOutput("results9")),

            tabPanel("2 · Results",
              div(class = "edaca-summary edaca-box", uiOutput("plain_summary")),
              fluidRow(
                column(4, downloadButton("download_report", "Download the report (HTML)")),
                column(4, downloadButton("download_model", "Download the trained model (.rds)")),
                column(4, helpText("The model can be loaded in the 'Predict new samples' tab to classify new samples without retraining."))),
              h4("Confusion matrix on the test samples"), plotlyOutput("cmPlot"),
              h4("Results per class (test samples)"), DTOutput("show_by_class_results"),
              downloadButton("download_by_class_results", "Download"),
              h4("What the numbers mean"), uiOutput("glossary")),

            tabPanel("3 · Genes",
              helpText("Which genes drive the classification. 'Model-based' uses the importance measure of the chosen algorithm (it can take a few minutes for random forests); 'univariate' ranks genes by how much their expression differs between classes (fast)."),
              fluidRow(
                column(5, radioButtons("imp_method", "Importance measure:",
                                       c("Model-based" = "model", "Univariate (ANOVA F, fast)" = "univariate"),
                                       inline = TRUE)),
                column(3, actionButton("run_importance", "Compute gene importance"))),
              verbatimTextOutput("importance_note"),
              plotlyOutput("importance_plot", height = "520px"),
              DTOutput("importance_table"),
              downloadButton("download_importance", "Download the gene table"),
              tags$hr(),
              h4("Expression of one gene by class"),
              uiOutput("gene_choice_ui"),
              plotlyOutput("gene_boxplot"),
              tags$hr(),
              h4("Pathway enrichment of the most important genes"),
              helpText("Tests whether the top genes are over-represented in MSigDB Hallmark or Reactome pathways, compared with all the genes expressed in the training samples (hypergeometric test, Benjamini-Hochberg FDR)."),
              fluidRow(
                column(4, selectInput("enr_collection", "Gene set collection:", edaca_collections)),
                column(4, sliderInput("enr_top", "Number of top genes:", min = 20, max = 300, value = 100, step = 10)),
                column(4, br(), actionButton("run_enrichment", "Run enrichment"))),
              verbatimTextOutput("enrichment_note"),
              DTOutput("enrichment_table")),

            tabPanel("4 · Samples",
              radioButtons("map_type", "Map:", c("PCA" = "pca", "UMAP" = "umap"), inline = TRUE),
              helpText("Map of the samples computed on the training samples with the genes used by the model; test samples are placed with the training parameters. Misclassified test samples are circled in black. PCA keeps the real distances along its axes (the percentage of variance is shown). UMAP shows groups of similar samples more clearly, but distances between groups and the size of the groups have no direct meaning, and the layout changes with the random seed."),
              plotlyOutput("pca_plot", height = "520px"),
              tags$hr(),
              h4("Heatmap of the most important genes"),
              helpText("Expression (z-score of log-CPM) of the top genes; samples ordered by class. It uses the gene ranking of the 'Genes' tab, or the variance ranking if importance has not been computed."),
              sliderInput("heat_n", "Number of genes:", min = 10, max = 100, value = 40, step = 5),
              plotlyOutput("heatmap_plot", height = "700px")),

            tabPanel("5 · Technical details",
              h4("Summary of the testing process"), verbatimTextOutput("summary"),
              h4("Summary of the training process"), verbatimTextOutput("summaryTrain"),
              h4("Training results (cross-validation)"), DTOutput("show_training_results"),
              h4("Cross-validated performance for each hyperparameter setting"), plotlyOutput("costPlot"),
              h4("Test result table"), DTOutput("show_result_summary"),
              h4("Prediction of each test sample"), DTOutput("show_result_classification"),
              h4("Global results on the test samples"), DTOutput("show_overall_results"),
              downloadButton("download_overall_results", "Download"),
              plotlyOutput("show_overall_results_plot"))
          )
        )
      )
    ),

    ## ---- Tab 2: compare all methods by cross-validation ------------------------
    tabPanel("Look for the Best Machine Learning Tools for your Data",
      sidebarLayout(
        sidebarPanel(
          expression_help, design_help,
          helpText("EDACA fits the selected algorithms on the training samples and ranks them by cross-validated Cohen's kappa. The test samples are not used for the ranking: choose one algorithm and evaluate it on the test set with the button below the ranking."),
          helpText("RRF, hda, spls, sparseLDA and bstSm are not selected by default because they are much slower than the other algorithms; you can add them to the list. bayesglm, BstLm and bstSm work with two classes only."),
          tags$hr(),
          checkboxInput("use_example2", "Use the example dataset (TCGA colon adenocarcinoma, CMS classes)", value = TRUE),
          fileInput("file1", "Upload an expression file",
                    accept = c("text/plain", "text/tab-separated-values", ".txt", ".tsv", ".gz", ".zip")),
          fileInput("file2", "Upload a design file",
                    accept = c("text/plain", "text/tab-separated-values", ".txt", ".tsv")),
          split_inputs("2"),
          uiOutput("exclude_ui2"),
          uiOutput("positive_ui2"),
          gene_source_inputs("2"),
          sliderInput("cross_val2", "Cross-validation folds:", min = 2, max = 10, value = 4, width = 200),
          sliderInput("tuneLength2", "Tuning grid size (values tried for each hyperparameter):", min = 1, max = 5, value = 3, width = 200),
          hint("With 1 some algorithms are compared with an unsuitable setting. Larger = fairer comparison but slower."),
          numericInput("seed2", "Random seed:", value = 2128, width = 200),
          checkboxGroupInput("methods2", "Algorithms to compare:",
                             choices = edaca_method_choices(),
                             selected = edaca_default_comparison, inline = TRUE),
          actionButton("run2", "Explore tools"),
          width = 10
        ),
        mainPanel(
          tabsetPanel(tabPanel("Data check", verbatimTextOutput("data_report2"),
                               downloadButton("download_design2", "Download the design file with this split"))),
          tags$hr(),
          tabsetPanel(tabPanel("Ranking by cross-validated kappa (training set only)", DTOutput("explore_methods"))),
          tags$hr(),
          uiOutput("choose_method_ui"),
          tabsetPanel(tabPanel("Test set: summary", verbatimTextOutput("chosen_summary"))),
          tabsetPanel(tabPanel("Test set: confusion matrix", DTOutput("chosen_confusion"))),
          tabsetPanel(tabPanel("Test set: class results", DTOutput("chosen_by_class"))),
          uiOutput("download_model2_ui"),
          helpText("For gene importance, sample maps and the report, run the chosen algorithm in the first tab with the same settings."),
          tags$hr()
        )
      )
    ),

    ## ---- Tab 3: predict new samples with a saved model ---------------------------
    tabPanel("Predict new samples",
      sidebarLayout(
        sidebarPanel(
          helpText("Classify new samples with a model saved by EDACA, without retraining."),
          radioButtons("model_source", "Model:",
                       c("Upload a model saved by EDACA (.rds)" = "upload",
                         "Use a ready-made model" = "pretrained")),
          conditionalPanel("input.model_source == 'upload'",
            fileInput("model_file", NULL, accept = ".rds"),
            hint("Only load model files from sources you trust.")),
          conditionalPanel("input.model_source == 'pretrained'",
            selectInput("pretrained_model", NULL, choices = pretrained_models()),
            hint("Ready-made models trained on public TCGA data (see each model's description).")),
          fileInput("new_counts", "Expression file of the new samples (raw read counts)",
                    accept = c("text/plain", "text/tab-separated-values", ".txt", ".tsv", ".gz", ".zip")),
          hint("Use the same gene identifiers as the model and a comparable pipeline (same annotation and quantification). The model normalises the new samples with the parameters of its training set, but it cannot correct batch effects: samples that look too different are flagged."),
          fileInput("new_labels", "Known classes of the new samples (optional)",
                    accept = c("text/plain", "text/tab-separated-values", ".txt", ".tsv")),
          hint("First row: sample IDs; second row: classes. Used only to measure the agreement."),
          actionButton("run_predict", "Predict!"),
          width = 10
        ),
        mainPanel(
          tabsetPanel(tabPanel("Model", verbatimTextOutput("model_card"))),
          tags$hr(),
          tabsetPanel(tabPanel("Predictions", verbatimTextOutput("predict_notes"), DTOutput("predictions"))),
          downloadButton("download_predictions", "Download predictions"),
          tags$hr(),
          tabsetPanel(tabPanel("New samples on the map of the training samples",
                               helpText("Grey: training samples. Coloured: new samples by predicted class; crosses mark samples outside the range of the training data."),
                               plotlyOutput("predict_pca", height = "520px"))),
          tags$hr(),
          tabsetPanel(tabPanel("Agreement with the known classes", verbatimTextOutput("predict_performance"),
                               DTOutput("predict_confusion"))),
          tags$hr()
        )
      )
    )
  )
))
