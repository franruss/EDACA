# EDACA 0.2.1 (14 December 2026)

**Automatic stratified split.** In both the training tab and the comparison tab you can now
choose "Automatic stratified split" instead of the T/F row of the design file.

- The samples of each class are assigned to training and test in the same proportion
  (`caret::createDataPartition`, function `make_stratified_split()`, the same one used by
  the benchmark). You choose the share of training samples (0.5 to 0.9, default 0.7) and the
  seed of the split (default 123); the same seed gives the same split.
- The split is drawn after the excluded classes are removed, so the proportions refer to the
  classes actually analysed.
- With the automatic split the design file can have only two rows (sample IDs and classes).
  Without a T/F row and without the automatic split, the app says what to do.
- "Download the design file with this split" saves the design actually used (samples kept,
  original class names, T/F applied) in the usual three-row format, to reuse or to publish
  it with the results.
- The data check, the HTML report and the saved model record the split (share and seed), and
  the draft Methods text describes it.
- Functions: `read_design_file()` accepts two rows, `validate_inputs(..., split =
  list(fraction, seed))`, new `write_design_file()`. Scripts that do not pass `split` behave
  exactly as before.

# EDACA 0.2.0 (14 December 2026)

Three corrections that were first applied in scripts/benchmark.R are now part of the app,
so the app and the benchmark of the paper compute everything in the same way.

1. **Class names.** After the excluded classes are removed, class labels are rewritten with
   letters, digits and underscores only (e.g. "Stage IIA" -> "Stage_IIA"), and the app says
   which names it changed. Some algorithms rewrite spaces and symbols in class names, and
   their predictions could then not be matched to the true classes. The positive class and the
   known classes uploaded in Tab 3 are accepted with either spelling.
2. **Missing predictions count as errors.** If an algorithm returns no usable prediction for a
   sample, the sample appears as "(no prediction)" in the predictions and in the confusion
   matrix and counts as wrong in accuracy, kappa and balanced accuracy. Before, it was
   silently dropped and the metrics were computed on fewer samples. Summaries report how many
   samples had no prediction (new function edaca_metrics()).
3. **Cross-validated kappa of the count-based algorithms** (PLDA, PLDA2, NBLDA, voomDLDA,
   voomDQDA, voomNSC) is computed by EDACA from out-of-fold predictions on its own stratified
   folds (new functions count_based_cv() and edaca_cv_performance()). The value returned by
   MLSeq was optimistic, above all for voomNSC. The ranking of Tab 2 shows which way each value
   was computed and, for the count-based algorithms, MLSeq's internal value for comparison;
   Tab 1 shows both. An algorithm that fails in every fold gets no value.

Also:
- The draft methods paragraph of the report describes the count-based algorithms correctly
  (TMM inside MLSeq, tuned on accuracy, kappa from out-of-fold predictions).
- scripts/benchmark.R uses the same functions as the app (edaca_clean_labels(),
  compare_methods()), keeps the check of files already in GDCdata, and also looks for the sex
  column of recent GDC releases ("sex", e.g. sex_at_birth), which replaced "gender".

Before publishing on Posit Connect Cloud, regenerate manifest.json:
rsconnect::writeManifest(appPrimaryDoc = "ui.R")  (no new packages are needed).
