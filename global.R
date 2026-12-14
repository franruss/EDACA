## EDACA: packages and options shared by ui.R and server.R.
## The pipeline functions live in R/edaca_core.R, which Shiny loads
## automatically (files in the R/ folder of the app).

library(shiny)
library(shinythemes)
library(DT)
library(plotly)
library(MLSeq)        # also attaches caret
library(DESeq2)
library(edgeR)

options(shiny.maxRequestSize = 70 * 1024^2)

## Parallel cross-validation on all available cores minus one.
## R/edaca_core.R is loaded after this file, so it is sourced here explicitly.
## On a 1-CPU instance nothing is started and the app runs sequentially.
## Set the environment variable EDACA_CORES to override the number of cores.
source("R/edaca_core.R", local = TRUE)
source("R/edaca_biology.R", local = TRUE)
edaca_cluster <- edaca_parallel_start(
  as.integer(Sys.getenv("EDACA_CORES", unset = edaca_cores())))
shiny::onStop(function() edaca_parallel_stop(edaca_cluster))
options(repos = BiocManager::repositories())   # lets Posit Connect resolve Bioconductor packages

## Packages that caret and MLSeq load on demand when a method is chosen.
## They are not attached at start-up (faster, less memory), but this block
## lets rsconnect / renv detect them as dependencies of the app.
if (FALSE) {
  library(party)          # cforest, ctree
  library(RRF); library(randomForest)   # RRF (caret needs both)
  library(kernlab)        # svmRadial
  library(earth); library(mda)   # bagFDA
  library(arm)            # bayesglm
  library(adaptDA)        # amdai (archived on CRAN: https://cran.r-project.org/src/contrib/Archive/adaptDA/)
  library(sparseLDA)      # sparseLDA
  library(MASS)           # lda
  library(spls)           # spls
  library(hda)            # hda
  library(nnet)           # nnet, pcaNNet, avNNet
  library(kknn)           # kknn
  library(glmnet)         # glmnet
  library(bst)            # BstLm, bstSm
  library(rpart)          # rpart
  library(ipred)          # treebag
  library(RSNNS)          # mlp
  library(pamr)           # pam
  library(AnnotationDbi); library(org.Hs.eg.db)   # gene symbol -> Ensembl
  library(BiocManager)
  library(foreach); library(doParallel); library(parallelly)   # parallel CV
  library(msigdbr)        # gene sets: enrichment and predefined gene lists
  library(uwot)           # UMAP sample map
  library(htmltools); library(jsonlite)   # HTML report
}
